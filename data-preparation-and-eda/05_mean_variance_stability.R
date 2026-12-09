# Retrospective mean and variance stability of tidally adjusted series
library(data.table)
library(ggplot2)

W <- 1080L
H <- 12L
step_hours <- 1L
seasons <- c("Winter", "Summer")
common <- fread("common_locations_winter_summer.csv", select=c("lat", "lon"))
stopifnot(nrow(common)>0L, all(is.finite(common$lat)), all(is.finite(common$lon)), !anyDuplicated(common))
setorder(common, lat, lon)

read_season <- function(season, suffix, completed=FALSE) {
  x <- fread(sprintf("hf_radar_%s_%s.csv", tolower(season), suffix), select=c("lat","lon","time","u","v","imputation"))
  x[, time := if (inherits(time,"POSIXt")) as.POSIXct(time,tz="UTC") else lubridate::ymd_hms(as.character(time),tz="UTC",quiet=TRUE)]
  stopifnot(nrow(x)>0L, !anyNA(x$time), !anyDuplicated(x, by=c("lat","lon","time")))
  setorder(x, lat, lon, time)
  loc <- unique(x[, .(lat,lon)])
  stopifnot(nrow(loc)==nrow(common), all(loc$lat==common$lat), all(loc$lon==common$lon))
  times <- sort(unique(x$time))
  stopifnot(length(times)>=W+H, all(diff(as.numeric(times))==3600), nrow(x)==nrow(common)*length(times))
  stopifnot(all(x[, .N, by=.(lat,lon)]$N==length(times)), all(x$imputation %in% c(0L,1L)))
  if (completed) stopifnot(all(is.finite(x$u)), all(is.finite(x$v))) else {
    stopifnot(all(is.na(x$u)|is.finite(x$u)), all(is.na(x$v)|is.finite(x$v)), all(x$imputation==as.integer(is.na(x$u)|is.na(x$v))))
    stopifnot(all(x[, .(eligible=mean(is.na(u))<0.5 & mean(is.na(v))<0.5), by=.(lat,lon)]$eligible))
  }
  x
}
library(tseries)
out_dir <- "mean_variance_stability"
plot_dir <- file.path(out_dir,"plots")
dir.create(plot_dir,recursive=TRUE,showWarnings=FALSE)

# Center before accumulating squared values to reduce cancellation.
rolling_stats <- function(z, origins) {
  mu <- mean(z); vv <- var(z); centered <- z-mu
  cs <- c(0,cumsum(centered)); cq <- c(0,cumsum(centered^2))
  s <- cs[origins+1L]-cs[origins-W+1L]
  q <- cq[origins+1L]-cq[origins-W+1L]
  m <- s/W; v <- pmax(0,(q-s^2/W)/(W-1L))
  data.table(window=seq_along(origins),full_mean=mu,train_mean=mu+m,full_variance=vv,train_variance=v,abs_mean_diff=abs(m),std_mean_diff=if(vv>0) abs(m)/sqrt(vv) else NA_real_,variance_ratio=if(vv>0) v/vv else NA_real_)
}
# Bartlett/Newey-West long-run variance, matching tseries::kpss.test.
# Fixed-lag p-values use the same asymptotic level-stationarity table.
kpss_one <- function(z) {
  n <- length(z)
  bandwidths <- c("Short", "Long", "Fixed 12", "Fixed 24", "Fixed 48", "Fixed 72")
  lags <- as.integer(c(trunc(4*(n/100)^0.25), trunc(12*(n/100)^0.25), 12, 24, 48, 72))
  ans <- data.table(bandwidth=bandwidths, lag=lags, statistic=NA_real_, p_value=NA_real_)
  if (n<8L || any(!is.finite(z)) || sd(z)==0) return(ans)
  e <- z-mean(z)
  eta <- sum(cumsum(e)^2)/n^2
  valid <- lags < n
  if (!any(valid)) return(ans)
  ac <- as.numeric(acf(e, lag.max=max(lags[valid]), type="covariance", demean=FALSE, plot=FALSE)$acf)
  for (i in which(valid)) {
    L <- lags[i]
    j <- seq_len(L)
    lrv <- ac[1L]+2*sum((1-j/(L+1))*ac[j+1L])
    if (!is.finite(lrv) || lrv<=0) next
    stat <- eta/lrv
    ans[i, `:=`(statistic=stat, p_value=approx(c(.347,.463,.574,.739),c(.10,.05,.025,.01),xout=stat,rule=2)$y)]
  }
  # Use package results for the original short and long specifications,
  # and check the custom implementation against both on every valid series.
  for (i in 1:2) {
    fit <- tryCatch(suppressWarnings(tseries::kpss.test(z,null="Level",lshort=i==1L)),error=function(e) NULL)
    if (is.null(fit)) { ans[i, `:=`(statistic=NA_real_,p_value=NA_real_)]; next }
    stopifnot(as.integer(fit$parameter)==lags[i], isTRUE(all.equal(ans$statistic[i],unname(fit$statistic),tolerance=1e-7)))
    ans[i, `:=`(statistic=unname(fit$statistic),p_value=fit$p.value)]
  }
  ans
}
finite_stat <- function(x,fun) { x <- x[is.finite(x)]; if(length(x)) fun(x) else NA_real_ }
q25 <- function(x) unname(quantile(x,.25))
q75 <- function(x) unname(quantile(x,.75))
q95 <- function(x) unname(quantile(x,.95))
summarize <- function(x,by_cols) x[, .(comparisons=.N,valid_standardized=sum(is.finite(std_mean_diff)),valid_variance=sum(is.finite(variance_ratio)),mean_abs_diff=mean(abs_mean_diff),median_abs_diff=median(abs_mean_diff),p95_abs_diff=q95(abs_mean_diff),median_std_diff=finite_stat(std_mean_diff,median),q25_std_diff=finite_stat(std_mean_diff,q25),q75_std_diff=finite_stat(std_mean_diff,q75),median_variance_ratio=finite_stat(variance_ratio,median),q25_variance_ratio=finite_stat(variance_ratio,q25),q75_variance_ratio=finite_stat(variance_ratio,q75)),by=by_cols]
run_season <- function(ss) {
  x <- read_season(ss,"ImpTidalAdj50",completed=TRUE)
  origins <- seq.int(W,uniqueN(x$time)-H,by=step_hours)
  rolling <- x[, rbindlist(list(cbind(component="u",rolling_stats(u,origins)),cbind(component="v",rolling_stats(v,origins)))),by=.(lat,lon)]
  rolling[, season := factor(ss,levels=seasons)]
  loc <- x[, rbindlist(list(cbind(component="u",kpss_one(u)),cbind(component="v",kpss_one(v)))),by=.(lat,lon)]
  domain <- x[, .(u=mean(u),v=mean(v)),by=time][order(time)]
  dom <- rbindlist(lapply(c("u","v"),function(cc) cbind(component=cc,kpss_one(domain[[cc]]))))
  loc[, season := factor(ss,levels=seasons)]; dom[, season := factor(ss,levels=seasons)]
  list(overall=summarize(rolling,c("season","component")),window=summarize(rolling,c("season","component","window")),loc=loc,domain=dom)
}
res <- lapply(seasons,run_season)
rolling_summary <- rbindlist(lapply(res,`[[`,"overall"))
window_summary <- rbindlist(lapply(res,`[[`,"window"))
kpss_by_location <- rbindlist(lapply(res,`[[`,"loc"))
kpss_domain <- rbindlist(lapply(res,`[[`,"domain"))
for (tab in list(kpss_by_location,kpss_domain)) tab[, Decision := fifelse(!is.finite(p_value),"Unavailable",fifelse(p_value<=.05,"Reject level stationarity","Do not reject level stationarity"))]
kpss_summary <- kpss_by_location[, .(Tested=sum(is.finite(p_value)),Rejected=sum(p_value<=.05,na.rm=TRUE),Not_rejected=sum(p_value>.05,na.rm=TRUE),Unavailable=sum(!is.finite(p_value))),by=.(season,component,bandwidth,lag)]
kpss_summary[, Rejection_pct := fifelse(Tested>0,100*Rejected/Tested,NA_real_)]
fwrite(rolling_summary,file.path(out_dir,"rolling_summary.csv"))
# rolling_summary <- fread(file.path(out_dir,"rolling_summary.csv"))
fwrite(window_summary,file.path(out_dir,"window_summary.csv"))
# window_summary <- fread(file.path(out_dir,"window_summary.csv")); window_summary[, season := factor(season,levels=seasons)]
fwrite(kpss_by_location,file.path(out_dir,"kpss_by_location.csv"))
# kpss_by_location <- fread(file.path(out_dir,"kpss_by_location.csv"))
fwrite(kpss_domain,file.path(out_dir,"kpss_domain.csv"))
# kpss_domain <- fread(file.path(out_dir,"kpss_domain.csv"))
fwrite(kpss_summary,file.path(out_dir,"kpss_summary.csv"))
# kpss_summary <- fread(file.path(out_dir,"kpss_summary.csv"))
plot_stability <- function(mid,lo,hi,ylab,filename,reference) {
  p <- ggplot(window_summary,aes(x=window,y=.data[[mid]]))+geom_ribbon(aes(ymin=.data[[lo]],ymax=.data[[hi]]),fill="grey75")+geom_hline(yintercept=reference,linetype="dashed",color="grey40")+geom_line(linewidth=.7)+facet_grid(component~season,labeller=labeller(component=c(u="Eastward (u)",v="Northward (v)")))+labs(x="Rolling training window",y=ylab)+theme_minimal(base_size=14)+theme(panel.grid.minor=element_blank())
  ggsave(file.path(plot_dir,filename),p,width=11,height=7,dpi=300)
}
plot_stability("median_std_diff","q25_std_diff","q75_std_diff","Standardized absolute mean difference","standardized_mean_differences.png",0)
plot_stability("median_variance_ratio","q25_variance_ratio","q75_variance_ratio","Training / full-season variance","variance_ratio.png",1)
# Full-season preprocessing and overlapping reference periods make these
# descriptive comparisons, not independent tests of forecasting-window stability.
# Bandwidth sensitivity: common lag axis and common rejection-rate scale.
p_kpss <- ggplot(kpss_summary,aes(lag,Rejection_pct,color=season,group=season))+geom_line(linewidth=.7)+geom_point(size=2)+facet_wrap(~component,labeller=labeller(component=c(u="Eastward (u)",v="Northward (v)")))+scale_x_continuous(breaks=sort(unique(kpss_summary$lag)))+scale_y_continuous(limits=c(0,100))+labs(x="KPSS truncation lag (hours)",y="Rejection rate (%)",color="Season")+theme_minimal(base_size=14)+theme(panel.grid.minor=element_blank(),legend.position="bottom")
ggsave(file.path(plot_dir,"kpss_bandwidth_sensitivity.png"),p_kpss,width=11,height=5,dpi=300)
# KPSS p-values are bounded by the tabulated range; spatial tests are dependent.
print(rolling_summary)
print(kpss_domain)
print(kpss_summary)
