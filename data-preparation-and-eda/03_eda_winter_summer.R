# ============================================================
# HF RADAR EDA: WINTER VS SUMMER
# NA50 = common original domain; Imp50 = completed velocities;
# ImpTidalAdj50 = completed, tidally adjusted velocities.
# Full-season descriptive analysis ONLY, not forecasting inputs.
# ============================================================
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(maps)
library(lubridate)
library(xtable)
library(tseries)

# 1. Configuration
season_levels <- c("Winter", "Summer")
stage_levels <- c("NA50", "Imp50", "ImpTidalAdj50")
comparison_stage_labels <- c(Imp50="Before tidal adjustment", ImpTidalAdj50="After tidal adjustment")
component_labels <- c(u="Eastward (u)", v="Northward (v)")
lag_max <- 72L
ccf_max <- 48L
adf_alpha <- 0.05
distance_bin_km <- 25
out_dir <- "eda_winter_summer"
plot_dir <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")
comparison_dir <- file.path(plot_dir, "comparison")
dir.create(comparison_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(plot_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
plot_theme <- theme_minimal(base_size=14) + theme(panel.grid.minor=element_blank(), axis.title=element_text(size=16), strip.text=element_text(size=14), legend.position="bottom")
season_factor <- function(x) factor(x, levels=season_levels)
stage_factor <- function(x) factor(x, levels=stage_levels)
component_factor <- function(x) factor(x, levels=c("u", "v"), labels=unname(component_labels))
save_latex <- function(df, filename, caption, label, digits=3) {
  print(xtable(as.data.frame(df), caption=caption, label=label, digits=digits), file=file.path(table_dir, filename), include.rownames=FALSE, caption.placement="top", table.placement="htbp")
}
save_plot <- function(p, filename, width=11, height=7) ggsave(file.path(plot_dir, filename), p, width=width, height=height, dpi=300)
save_comparison <- function(p, filename, width=11, height=7) ggsave(file.path(comparison_dir, filename), p, width=width, height=height, dpi=300)
safe_cor <- function(x,y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok)<2L || sd(x[ok])==0 || sd(y[ok])==0) return(NA_real_)
  cor(x[ok],y[ok])
}

# 2. Read and verify the common domain and aligned hourly grids
common_locations <- read_csv("common_locations_winter_summer.csv", show_col_types=FALSE) %>% select(lat,lon) %>% arrange(lat,lon)
stopifnot(nrow(common_locations)>0L, !anyDuplicated(common_locations), all(is.finite(common_locations$lat)), all(is.finite(common_locations$lon)))
read_stage <- function(ss, st) {
  filename <- paste0("hf_radar_",tolower(ss),"_",st,".csv")
  x <- read_csv(filename, col_types=cols(time=col_datetime(), lat=col_double(), lon=col_double(), u=col_double(), v=col_double(), imputation=col_integer()), show_col_types=FALSE) %>% select(lat,lon,time,u,v,imputation) %>% arrange(lat,lon,time)
  stopifnot(nrow(x)>0L, !anyNA(x$time), !anyDuplicated(x[c("lat","lon","time")]), all(x$imputation %in% c(0L,1L)))
  times <- seq(min(x$time),max(x$time),by="hour")
  locs <- distinct(x,lat,lon)
  stopifnot(isTRUE(all.equal(locs,common_locations,tolerance=0,check.attributes=FALSE)), identical(as.numeric(sort(unique(x$time))),as.numeric(times)), nrow(x)==nrow(locs)*length(times))
  stopifnot(all(is.na(x$u)|is.finite(x$u)),all(is.na(x$v)|is.finite(x$v)))
  if (st=="NA50") stopifnot(all(x$imputation==as.integer(is.na(x$u)|is.na(x$v)))) else stopifnot(all(is.finite(x$u)),all(is.finite(x$v)))
  x
}
data_list <- setNames(lapply(season_levels,function(ss) {
  d <- setNames(lapply(stage_levels,function(st) read_stage(ss,st)),stage_levels)
  raw <- d$NA50
  for (st in stage_levels[-1]) stopifnot(identical(raw[c("lat","lon","time","imputation")],d[[st]][c("lat","lon","time","imputation")]))
  for (cc in c("u","v")) {
    ok <- !is.na(raw[[cc]])
    stopifnot(all(raw[[cc]][ok]==d$Imp50[[cc]][ok]))
  }
  stopifnot(all((raw %>% group_by(lat,lon) %>% summarise(ok=mean(is.na(u))<0.5 & mean(is.na(v))<0.5,.groups="drop"))$ok))
  d
}),season_levels)

# 3. Marginal statistics for all stages; density for adjusted velocities
collect <- function(stages,fun) bind_rows(lapply(season_levels,function(ss) bind_rows(lapply(stages,function(st) fun(data_list[[ss]][[st]]) %>% mutate(Season=season_factor(ss),Stage=stage_factor(st))))))
# Compute exact marginal statistics one stage at a time to limit memory use.
descriptive_table <- collect(stage_levels,function(x) bind_rows(lapply(c("u","v"),function(cc) {
  z <- x[[cc]][is.finite(x[[cc]])]
  tibble(component=cc,N=length(z),Mean=mean(z),SD=sd(z),Min=min(z),Q1=quantile(z,.25),Median=median(z),Q3=quantile(z,.75),Max=max(z))
}))) %>% mutate(component=component_factor(component)) %>% select(Season,Stage,component,everything())
descriptive_table <- descriptive_table %>% mutate(Stage=recode(as.character(Stage), NA50="Original observations", Imp50="Before tidal adjustment", ImpTidalAdj50="After tidal adjustment"))
write_csv(descriptive_table,file.path(table_dir,"eda_descriptive_statistics.csv"))
# descriptive_table <- read_csv(file.path(table_dir,"eda_descriptive_statistics.csv"),show_col_types=FALSE)
save_latex(descriptive_table,"eda_descriptive_statistics.tex","Marginal velocity statistics for original observations and completed series before and after tidal adjustment.","tab:eda_descriptive")
# Evaluate KDE on each complete marginal series, then plot only the density grid.
density_curves <- collect("ImpTidalAdj50",function(x) bind_rows(lapply(c("u","v"),function(cc) {
  z <- x[[cc]]
  if(length(z)<2L || sd(z)==0) return(tibble(component=character(),velocity=double(),density=double()))
  d <- density(z,n=512L)
  tibble(component=cc,velocity=d$x,density=d$y)
}))) %>% mutate(component=component_factor(component))
p_density <- ggplot(density_curves,aes(velocity,density,color=Season)) + geom_line(linewidth=.8) + facet_wrap(~component,ncol=1,scales="free_x") + labs(x="Velocity (m/s)",y="Density",color="Season") + plot_theme
save_plot(p_density,"eda_uv_density_winter_summer.png",8,7)

# 4. Domain-average series (fixed spatial domain for completed stages)
domain_ts <- collect("ImpTidalAdj50",function(x) x %>% group_by(time) %>% summarise(mean_u=mean(u,na.rm=TRUE),mean_v=mean(v,na.rm=TRUE),n_u=sum(is.finite(u)),n_v=sum(is.finite(v)),.groups="drop")) %>% mutate(across(c(mean_u,mean_v),~ifelse(is.nan(.x),NA_real_,.x)))
write_csv(domain_ts,file.path(table_dir,"eda_domain_average_time_series.csv"))
# domain_ts <- read_csv(file.path(table_dir,"eda_domain_average_time_series.csv"),col_types=cols(time=col_datetime()),show_col_types=FALSE) %>% mutate(Season=season_factor(Season),Stage=stage_factor(Stage))
domain_long <- domain_ts %>% pivot_longer(c(mean_u,mean_v),names_prefix="mean_",names_to="component",values_to="value") %>% mutate(component=component_factor(component))
p_domain_adjusted <- ggplot(domain_long,aes(time,value)) + geom_line(linewidth=.35) + facet_grid(component~Season,scales="free_x") + labs(x="Time (UTC)",y="Domain-average velocity (m/s)") + plot_theme
save_plot(p_domain_adjusted,"eda_domain_average_uv_time_series.png",13,7)

# 5. Spatial summaries and contemporaneous cross-component correlation
spatial_summary <- collect("ImpTidalAdj50",function(x) x %>% group_by(lat,lon) %>% summarise(mean_u=mean(u,na.rm=TRUE),mean_v=mean(v,na.rm=TRUE),sd_u=sd(u,na.rm=TRUE),sd_v=sd(v,na.rm=TRUE),cor_uv=safe_cor(u,v),.groups="drop"))
write_csv(spatial_summary,file.path(table_dir,"eda_spatial_summary_by_location.csv"))
# spatial_summary <- read_csv(file.path(table_dir,"eda_spatial_summary_by_location.csv"),show_col_types=FALSE) %>% mutate(Season=season_factor(Season),Stage=stage_factor(Stage))
world_map <- map_data("world")
map_base <- ggplot() + geom_polygon(data=world_map,aes(long,lat,group=group),fill="grey90",color="grey40",linewidth=.25) + coord_quickmap(xlim=range(common_locations$lon)+c(-.5,.5),ylim=range(common_locations$lat)+c(-.5,.5),expand=FALSE) + labs(x="Longitude",y="Latitude") + plot_theme
bar_guide <- guide_colorbar(barwidth=grid::unit(12,"cm"))
mean_map <- spatial_summary %>% filter(Stage=="ImpTidalAdj50") %>% pivot_longer(c(mean_u,mean_v),names_prefix="mean_",names_to="component",values_to="value") %>% mutate(component=component_factor(component))
lim <- max(abs(mean_map$value),na.rm=TRUE); if(lim==0) lim <- 1
p_mean <- map_base + geom_point(data=mean_map,aes(lon,lat,color=value),size=.8) + facet_grid(component~Season) + scale_color_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-lim,lim),name="Mean velocity (m/s)",guide=bar_guide)
save_plot(p_mean,"eda_spatial_mean_uv_heatmap.png",11,8)
sd_map <- spatial_summary %>% filter(Stage=="ImpTidalAdj50") %>% pivot_longer(c(sd_u,sd_v),names_prefix="sd_",names_to="component",values_to="value") %>% mutate(component=component_factor(component))
for (cc in levels(sd_map$component)) {
  suffix <- if(cc==component_labels[["u"]]) "u" else "v"
  p_adjusted <- map_base + geom_point(data=filter(sd_map,component==cc,Stage=="ImpTidalAdj50"),aes(lon,lat,color=value),size=.8) + facet_wrap(~Season,nrow=1) + scale_color_viridis_c(limits=c(0,max(sd_map$value,na.rm=TRUE)),name="SD (m/s)",guide=bar_guide)
  save_plot(p_adjusted,paste0("eda_spatial_sd_",suffix,".png"),10,6)
}
location_correlation <- spatial_summary %>% filter(Stage=="ImpTidalAdj50") %>% select(Season,lat,lon,cor_uv)
cor_summary <- location_correlation %>% group_by(Season) %>% summarise(N=sum(is.finite(cor_uv)),Mean=mean(cor_uv,na.rm=TRUE),Median=median(cor_uv,na.rm=TRUE),Mean_abs=mean(abs(cor_uv),na.rm=TRUE),Q1=quantile(cor_uv,.25,na.rm=TRUE),Q3=quantile(cor_uv,.75,na.rm=TRUE),.groups="drop")
write_csv(cor_summary,file.path(table_dir,"eda_uv_correlation_summary.csv"))
# cor_summary <- read_csv(file.path(table_dir,"eda_uv_correlation_summary.csv"),show_col_types=FALSE)
save_latex(cor_summary,"eda_uv_correlation_summary.tex","Location-wise contemporaneous correlation between u and v.","tab:eda_uv_cor")
p_cor_adjusted <- map_base + geom_point(data=location_correlation,aes(lon,lat,color=cor_uv),size=.8) + facet_wrap(~Season,nrow=1) + scale_color_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-1,1),name="Correlation (u, v)",guide=bar_guide)
save_plot(p_cor_adjusted,"eda_spatial_uv_correlation.png",10,6)

# 6. Variance reduction after tidal adjustment (not a causal attribution)
before_sd <- collect("Imp50",function(x) x %>% group_by(lat,lon) %>% summarise(sd_u=sd(u),sd_v=sd(v),.groups="drop"))
tidal_variance <- bind_rows(before_sd,select(spatial_summary,Season,Stage,lat,lon,sd_u,sd_v)) %>% select(Season,Stage,lat,lon,sd_u,sd_v) %>% pivot_longer(c(sd_u,sd_v),names_prefix="sd_",names_to="component",values_to="sd") %>% mutate(variance=sd^2) %>% select(-sd) %>% pivot_wider(names_from=Stage,values_from=variance) %>% mutate(reduction_pct=if_else(Imp50>0,100*(1-ImpTidalAdj50/Imp50),NA_real_),component=component_factor(component))
write_csv(tidal_variance,file.path(table_dir,"eda_tidal_variance_reduction.csv"))
# tidal_variance <- read_csv(file.path(table_dir,"eda_tidal_variance_reduction.csv"),show_col_types=FALSE)
p_tide <- map_base + geom_point(data=tidal_variance,aes(lon,lat,color=reduction_pct),size=.8) + facet_grid(component~Season) + scale_color_viridis_c(name="Variance reduction (%)",guide=bar_guide)
save_comparison(p_tide,"eda_tidal_variance_reduction.png",11,8)

# 7. ACF, PACF and lagged CCF. Never remove timestamps to close gaps.
valid_series <- function(x) length(x)>2L && all(is.finite(x)) && is.finite(sd(x)) && sd(x)>0
acf_values <- function(x,type="correlation") {
  L <- min(lag_max,length(x)-1L)
  if (!valid_series(x)) return(tibble(lag=integer(),value=double()))
  a <- if(type=="partial") pacf(x,lag.max=L,plot=FALSE) else acf(x,lag.max=L,plot=FALSE)
  tibble(lag=as.integer(a$lag),value=as.numeric(a$acf))
}
domain_acf <- domain_long %>% group_by(Season,Stage,component) %>% group_modify(~acf_values(arrange(.x,time)$value)) %>% ungroup()
write_csv(domain_acf,file.path(table_dir,"eda_domain_acf.csv"))
# domain_acf <- read_csv(file.path(table_dir,"eda_domain_acf.csv"),show_col_types=FALSE) %>% mutate(Season=season_factor(Season),Stage=stage_factor(Stage))
p_acf_adjusted <- ggplot(domain_acf,aes(lag,value)) + geom_hline(yintercept=0,color="grey60") + geom_segment(aes(xend=lag,y=0,yend=value)) + facet_grid(component~Season) + labs(x="Lag (hours)",y="ACF") + plot_theme
save_plot(p_acf_adjusted,"eda_domain_acf.png")
domain_pacf <- domain_long %>% group_by(Season,Stage,component) %>% group_modify(~acf_values(arrange(.x,time)$value,"partial")) %>% ungroup()
write_csv(domain_pacf,file.path(table_dir,"eda_domain_pacf.csv"))
# domain_pacf <- read_csv(file.path(table_dir,"eda_domain_pacf.csv"),show_col_types=FALSE) %>% mutate(Season=season_factor(Season),Stage=stage_factor(Stage))
p_pacf <- ggplot(domain_pacf,aes(lag,value)) + geom_hline(yintercept=0,color="grey60") + geom_segment(aes(xend=lag,y=0,yend=value)) + facet_grid(component~Season) + labs(x="Lag (hours)",y="PACF") + plot_theme
save_plot(p_pacf,"eda_domain_pacf.png")
location_dependence <- collect("ImpTidalAdj50",function(x) x %>% group_by(lat,lon) %>% group_modify(~{
  d <- arrange(.x,time)
  a <- bind_rows(lapply(c("u","v"),function(cc) bind_rows(mutate(acf_values(d[[cc]]),Diagnostic="ACF"),mutate(acf_values(d[[cc]],"partial"),Diagnostic="PACF")) %>% mutate(component=cc)))
  b <- if(valid_series(d$u)&&valid_series(d$v)) { z <- ccf(d$u,d$v,lag.max=min(ccf_max,nrow(d)-1L),plot=FALSE); tibble(lag=as.integer(z$lag),value=as.numeric(z$acf),Diagnostic="CCF",component="u, v") } else tibble(lag=integer(),value=double(),Diagnostic=character(),component=character())
  bind_rows(a,b)
}) %>% ungroup())
# R ccf(u,v) at lag k estimates cor(u[t+k],v[t]).
dependence_summary <- location_dependence %>% group_by(Season,Diagnostic,component,lag) %>% summarise(N=n(),Median=median(value),Q25=quantile(value,.25),Q75=quantile(value,.75),Mean_abs=mean(abs(value)),.groups="drop")
write_csv(dependence_summary,file.path(table_dir,"eda_location_lag_dependence.csv"))
# dependence_summary <- read_csv(file.path(table_dir,"eda_location_lag_dependence.csv"),show_col_types=FALSE) %>% mutate(Season=season_factor(Season))
for (dd in c("ACF","PACF","CCF")) {
  z <- filter(dependence_summary,Diagnostic==dd)
  if(nrow(z)>0L) {
    p <- ggplot(z,aes(lag,Median)) + geom_ribbon(aes(ymin=Q25,ymax=Q75),fill="grey75") + geom_hline(yintercept=0,color="grey50") + geom_line() + facet_grid(component~Season) + labs(x="Lag (hours)",y=dd) + plot_theme
    save_plot(p,paste0("eda_location_",tolower(dd),".png"))
  }
}
rm(location_dependence)

# 8. Smoothed velocity spectra at locations; average spectra, not average velocities.
spectral_values <- function(x) {
  if(!valid_series(x) || length(x)<8L) return(tibble(frequency=double(),spectral_density=double()))
  z <- spectrum(x,spans=3,taper=0,log="no",plot=FALSE)
  tibble(frequency=z$freq,spectral_density=as.numeric(z$spec))
}
spectral_summary <- collect(stage_levels[-1],function(x) {
  z <- x %>% group_by(lat,lon) %>% group_modify(~{d <- arrange(.x,time); bind_rows(mutate(spectral_values(d$u),component="u"),mutate(spectral_values(d$v),component="v"))}) %>% ungroup()
  z %>% group_by(component,frequency) %>% summarise(N=n(),spectral_density=mean(spectral_density),.groups="drop")
}) %>% mutate(component=component_factor(component))
write_csv(spectral_summary,file.path(table_dir,"eda_velocity_spectrum.csv"))
# spectral_summary <- read_csv(file.path(table_dir,"eda_velocity_spectrum.csv"),show_col_types=FALSE) %>% mutate(Season=season_factor(Season),Stage=stage_factor(Stage))
if(nrow(spectral_summary)>0L) save_comparison(ggplot(spectral_summary,aes(frequency,spectral_density,color=Stage)) + geom_line(linewidth=.5) + facet_grid(component~Season,scales="free_y") + labs(x="Frequency (cycles/hour)",y="Mean spectral density",color="Tidal adjustment") + scale_color_discrete(labels=comparison_stage_labels) + plot_theme,"eda_velocity_periodogram_comparison.png")
if(nrow(filter(spectral_summary,Stage=="ImpTidalAdj50"))>0L) save_plot(ggplot(filter(spectral_summary,Stage=="ImpTidalAdj50"),aes(frequency,spectral_density)) + geom_line(linewidth=.5) + facet_grid(component~Season,scales="free_y") + labs(x="Frequency (cycles/hour)",y="Mean spectral density") + plot_theme,"eda_velocity_periodogram.png")

# 9. ADF tests on complete adjusted series (unit-root null, not proof of stationarity)
run_adf <- function(x) {
  k <- trunc((length(x)-1)^(1/3))
  if(length(x)<10L || !valid_series(x)) return(tibble(Statistic=NA_real_,p_value=NA_real_,ADF_lags=k))
  tryCatch({a <- suppressWarnings(tseries::adf.test(x,k=k)); tibble(Statistic=unname(a$statistic),p_value=a$p.value,ADF_lags=k)},error=function(e) tibble(Statistic=NA_real_,p_value=NA_real_,ADF_lags=k))
}
adf_table <- domain_long %>% group_by(Season,component) %>% group_modify(~run_adf(arrange(.x,time)$value)) %>% ungroup()
write_csv(adf_table,file.path(table_dir,"eda_adf_tests.csv"))
# adf_table <- read_csv(file.path(table_dir,"eda_adf_tests.csv"),show_col_types=FALSE)
save_latex(adf_table,"eda_adf_tests.tex","ADF tests on tidally adjusted domain-average velocities.","tab:eda_adf",4)
adf_by_location <- collect("ImpTidalAdj50",function(x) x %>% group_by(lat,lon) %>% group_modify(~{d <- arrange(.x,time); bind_rows(mutate(run_adf(d$u),component="u"),mutate(run_adf(d$v),component="v"))}) %>% ungroup()) %>% mutate(Decision=case_when(is.na(p_value)~"Unavailable",p_value<=adf_alpha~"Reject unit root",TRUE~"Do not reject unit root"))
write_csv(adf_by_location,file.path(table_dir,"eda_adf_by_location.csv"))
# adf_by_location <- read_csv(file.path(table_dir,"eda_adf_by_location.csv"),show_col_types=FALSE)
adf_summary <- adf_by_location %>% group_by(Season,component) %>% summarise(Tested=sum(!is.na(p_value)),Rejected=sum(p_value<=adf_alpha,na.rm=TRUE),Not_rejected=sum(p_value>adf_alpha,na.rm=TRUE),Unavailable=sum(is.na(p_value)),Rejection_pct=if_else(Tested>0,100*Rejected/Tested,NA_real_),.groups="drop")
write_csv(adf_summary,file.path(table_dir,"eda_adf_summary.csv"))
# adf_summary <- read_csv(file.path(table_dir,"eda_adf_summary.csv"),show_col_types=FALSE)
save_latex(adf_summary,"eda_adf_summary.tex","Location-wise ADF unit-root rejection rates at the nominal 5 percent level.","tab:eda_adf_location",2)

# 10. Spatial dependence: contemporaneous Pearson correlation vs great-circle distance.
# All unique unordered location pairs, separately for u and v. Block computation
# avoids allocating a full distance and correlation matrix simultaneously.
spatial_distance_summary <- function(x) {
  loc <- distinct(x,lat,lon) %>% arrange(lat,lon)
  N <- nrow(loc); Tn <- n_distinct(x$time)
  if(N<2L) return(tibble(component=character(),distance_mid_km=double(),N=integer(),Mean=double(),SD=double()))
  x <- arrange(x,lat,lon,time)
  phi <- loc$lat*pi/180; lam <- loc$lon*pi/180
  result <- list()
  for(cc in c("u","v")) {
    M <- matrix(x[[cc]],nrow=Tn,ncol=N)
    s <- apply(M,2,sd); good <- is.finite(s)&s>0
    Z <- matrix(0,Tn,N)
    if(any(good)) Z[,good] <- scale(M[,good,drop=FALSE])
    blocks <- split(seq_len(N),ceiling(seq_len(N)/128L))
    parts <- lapply(blocks,function(ii) {
      a <- sin(outer(phi[ii],phi,"-")/2)^2 + outer(cos(phi[ii]),cos(phi))*sin(outer(lam[ii],lam,"-")/2)^2
      distance <- 6371*2*asin(sqrt(pmin(1,pmax(0,a))))
      r <- crossprod(Z[,ii,drop=FALSE],Z)/(Tn-1)
      keep <- outer(ii,seq_len(N),"<") & outer(good[ii],good,"&")
      tibble(bin=floor(distance[keep]/distance_bin_km),r=r[keep]) %>% group_by(bin) %>% summarise(N=n(),S=sum(r),SS=sum(r^2),.groups="drop")
    })
    result[[cc]] <- bind_rows(parts) %>% group_by(bin) %>% summarise(N=sum(N),S=sum(S),SS=sum(SS),.groups="drop") %>% mutate(Mean=S/N,SD=if_else(N>1,sqrt(pmax(0,(SS-S^2/N)/pmax(1,N-1))),NA_real_),distance_mid_km=(bin+.5)*distance_bin_km,component=cc) %>% select(component,distance_mid_km,N,Mean,SD)
  }
  bind_rows(result)
}
spatial_dependence <- collect("ImpTidalAdj50",spatial_distance_summary) %>% mutate(component=component_factor(component))
write_csv(spatial_dependence,file.path(table_dir,"eda_spatial_distance_dependence.csv"))
# spatial_dependence <- read_csv(file.path(table_dir,"eda_spatial_distance_dependence.csv"),show_col_types=FALSE) %>% mutate(Season=season_factor(Season))
if(nrow(spatial_dependence)>0L) save_plot(ggplot(spatial_dependence,aes(distance_mid_km,Mean,color=Season)) + geom_hline(yintercept=0,color="grey60") + geom_line() + geom_point(size=1) + facet_wrap(~component,ncol=1) + labs(x="Distance (km)",y="Mean spatial correlation",color="Season") + plot_theme,"eda_spatial_distance_dependence.png",10,7)
cat("EDA complete. Plots:",plot_dir,"; tables:",table_dir,"\n")
