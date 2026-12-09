# Forecast verification availability (original observations)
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

out_dir <- "forecast_pair_availability"
dir.create(out_dir, showWarnings=FALSE)
count_pairs <- function(x, ss) {
  origins <- seq.int(W, uniqueN(x$time)-H, by=step_hours)
  ans <- x[, {
    observed <- imputation==0L
    cs <- c(0,cumsum(observed))
    eligible <- (cs[origins+1L]-cs[origins-W+1L])/W >= 0.5
    rbindlist(lapply(seq_len(H), function(h) {
      valid <- observed[origins+h]
      data.table(horizon=h, potential_pairs=length(origins), n_pairs=sum(valid), gm_eligible_pairs=sum(valid & eligible), gm_eligible_windows=sum(eligible))
    }))
  }, by=.(lat,lon)]
  ans[, season := factor(ss, levels=seasons)]
  ans
}
pairs <- rbindlist(lapply(seasons,function(ss) count_pairs(read_season(ss,"NA50"),ss)))
stopifnot(all(pairs$gm_eligible_pairs<=pairs$n_pairs), all(pairs$n_pairs<=pairs$potential_pairs))
summary_table <- pairs[, .(locations=.N, min=min(n_pairs), q1=quantile(n_pairs,.25), median=median(n_pairs), mean=mean(n_pairs), q3=quantile(n_pairs,.75), max=max(n_pairs), total_pairs=sum(n_pairs), potential_pairs=sum(potential_pairs), gm_eligible_pairs=sum(gm_eligible_pairs), availability_pct=100*sum(n_pairs)/sum(potential_pairs), gm_availability_pct=100*sum(gm_eligible_pairs)/sum(potential_pairs)), by=.(season,horizon)]
setorder(summary_table,season,horizon)
fwrite(pairs,file.path(out_dir,"pairs_by_location.csv"))
# pairs <- fread(file.path(out_dir,"pairs_by_location.csv")); pairs[, season := factor(season,levels=seasons)]
fwrite(summary_table,file.path(out_dir,"pairs_summary_by_horizon.csv"))
# summary_table <- fread(file.path(out_dir,"pairs_summary_by_horizon.csv")); summary_table[, season := factor(season,levels=seasons)]
# Eligibility follows the GM without-imputation code: at least half of training
# hours must have an originally observed pair. These counts do not certify fits.
pdat <- melt(summary_table,id.vars=c("season","horizon"),measure.vars=c("availability_pct","gm_availability_pct"),variable.name="criterion",value.name="percentage")
pdat[, criterion := factor(criterion,levels=c("availability_pct","gm_availability_pct"),labels=c("Observed verification","Observed verification and eligible training"))]
p <- ggplot(pdat,aes(horizon,percentage,color=criterion,linetype=criterion))+geom_line(linewidth=.8)+geom_point(size=1.5)+facet_wrap(~season,nrow=1)+scale_x_continuous(breaks=seq_len(H))+
  scale_y_continuous(breaks = scales::breaks_pretty(n = 5),expand = expansion(mult = 0.05))+
  labs(x="Forecast horizon (hours)",y="Available pairs (%)",color=NULL,linetype=NULL)+theme_minimal(base_size=14)+theme(legend.position="bottom",panel.grid.minor=element_blank())
ggsave(file.path(out_dir,"forecast_pair_availability.png"),p,width=11,height=5,dpi=300)
print(summary_table[horizon %in% c(1L,H)])
