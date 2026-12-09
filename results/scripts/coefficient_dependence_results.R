# Descriptive coefficient dependence; run from ocean_currents. No model fitting.
suppressPackageStartupMessages({library(DBI); library(duckdb); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(maps); library(knitr)})
root <- getwd(); input <- file.path(root, 'Combined Analysis R', 'combined'); out <- file.path(root, 'Coefficient Dependence Analysis')
for (d in c('csv','tex','png','audit')) dir.create(file.path(out,d), recursive=TRUE, showWarnings=FALSE)
methods <- c('Sparse MV ARX','Sparse UV ARX','Sparse MV ARX-neighbor','Sparse UV ARX-neighbor'); labels <- c('MV-ARX','UV-ARX','MV-ARX-N','UV-ARX-N')
ratio <- function(a,b) ifelse(is.finite(b) & b>0,a/b,NA_real_)
mn <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
mx <- function(x) if(any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
write <- function(x,n) write_csv(x,file.path(out,'csv',paste0(n,'.csv')))
plot_results <- function(loc, temporal, lag_data, perf, out) {
  # Figures: all location summaries are equal-window means; regional means weight locations equally.
  fmt<-function(z) mutate(z,method=factor(method,levels=methods,labels=labels),Season=factor(Season,levels=c('Winter','Summer')))
  save<-function(p,n,w=14,h=8) {
    p <- p + theme(text = element_text(size = 18), plot.title = element_blank(), plot.subtitle = element_blank(), axis.title = element_text(size = 22), axis.text = element_text(size = 18), strip.text = element_text(size = 20, face = "bold"), legend.title = element_text(size = 20), legend.text = element_text(size = 18), legend.position = "bottom", legend.box.spacing = grid::unit(0.5, "cm"), panel.spacing = grid::unit(0.8, "lines"))
    sc <- p$scales$get_scales('colour')
    if (!is.null(sc) && !sc$is_discrete()) p <- p + guides(colour = guide_colourbar(barwidth = grid::unit(0.65 * w, "in"), barheight = grid::unit(0.25, "in"), title.position = "top", title.hjust = 0.5))
    ggsave(file.path(out,'png',paste0(n,'.png')),p,width=w,height=h,dpi=300)
  }
  theme_set(theme_minimal(base_size=14)+theme(legend.position='bottom',plot.title=element_text(face='bold')))
  world<-map_data('world'); xl<-range(loc$lon,na.rm=TRUE)+c(-.5,.5); yl<-range(loc$lat,na.rm=TRUE)+c(-.5,.5)
  mapplot<-function(z,metric){p<-ggplot(fmt(z),aes(lon,lat))+geom_polygon(data=world,aes(long,lat,group=group),inherit.aes=FALSE,fill='grey90',colour='grey60',linewidth=.15)+geom_point(aes(colour=.data[[metric]]),size=1.3)+facet_grid(Season~method)+coord_fixed(xlim=xl,ylim=yl,expand=FALSE)+labs(title=metric,x='Longitude',y='Latitude',colour=metric); if(metric=='asymmetry') p+scale_colour_gradient2(low='blue',mid='white',high='red',limits=c(-1,1),na.value='grey70') else p+scale_colour_viridis_c(na.value='grey70',limits=if(grepl('mass',metric)) NULL else c(0,1))}
  for(metric in c('own_same_mass','own_cross_mass','cross_index','asymmetry','v_to_u','u_to_v','neighbor_index','neighbor_cross','neighbor_u','neighbor_v','cross_stable_v_to_u','cross_stable_u_to_v','mean_abs_cor')) save(mapplot(loc,metric),paste0('map_',metric),20,10)
  for(metric in c('mean_estimate','mean_abs','mean_boot','selection_rate')) save(ggplot(fmt(lag_data),aes(lag,.data[[metric]],colour=grp))+geom_line()+facet_grid(Season~method,scales='free_y')+labs(x='Lag (hours)',y=metric,colour='Coefficient group'),paste0('lag_',metric),20,10)
  for(metric in c('cross_index','asymmetry','neighbor_index','neighbor_cross')) save(ggplot(fmt(temporal),aes(window_id,.data[[metric]],colour=method))+geom_line()+facet_wrap(~Season)+labs(x='Rolling window',y=metric),paste0('temporal_',metric))
  save(ggplot(fmt(loc),aes(matched_cross_index,mean_abs_cor))+geom_point(alpha=.4,size=.8)+facet_grid(Season~method)+labs(x='Cross-component coefficient mass fraction',y='Mean absolute residual correlation'),'cross_vs_residual',18,9)
  for(cmp in unique(perf$comparison)){z<-fmt(filter(perf,comparison==cmp)); metric<-if(cmp=='Joint estimation') 'cross_index' else 'neighbor_index'; save(ggplot(z,aes(.data[[metric]],improvement))+geom_hline(yintercept=0,linetype=2)+geom_point(alpha=.4,size=.8)+facet_grid(Season+component~method)+labs(x=metric,y='Matched pooled RMSE improvement (%)'),paste0('forecast_',gsub(' ','_',cmp)),18,12)}
}
main <- function(){
  con <- dbConnect(duckdb()); on.exit(dbDisconnect(con,shutdown=TRUE),add=TRUE)
  q <- function(x) as.character(dbQuoteString(con,x))
  run <- function(sql) dbExecute(con,sql)
  get <- function(sql) dbGetQuery(con,sql)
  scan <- function(path) paste0('read_parquet(',paste(q(path),collapse=','),')')
  scans <- function(paths) paste0('read_parquet([',paste(q(paths),collapse=','),'])')
  spill <- tempfile('dependence_',tmpdir=tempdir()); dir.create(spill); on.exit(unlink(spill,recursive=TRUE),add=TRUE,after=TRUE)
  run(paste0('SET temp_directory=',q(spill))); run(paste0('SET memory_limit=',q(Sys.getenv('DUCKDB_MEMORY_LIMIT','8GB')))); run(paste0('SET threads=',as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','1')))); run('SET preserve_insertion_order=false')
  batch_size <- as.integer(Sys.getenv('COEF_BATCH_SIZE','100')); test_n <- as.integer(Sys.getenv('COEF_TEST_LOCATIONS','0'))
  stopifnot(!is.na(batch_size),batch_size>0,!is.na(test_n),test_n>=0)
  if(test_n>0) {out <- paste0(out,' TEST'); for(d in c('csv','tex','png','audit')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)}
  write <- function(x,n) write_csv(x,file.path(out,'csv',paste0(n,'.csv')))
  checkpoint <- Sys.getenv('COEF_CHECKPOINT_DIR',file.path('/gpfs/sharedfs1/R_temp',Sys.getenv('USER'),'coef_dependence_v2'))
  checkpoint <- file.path(checkpoint,paste0('batch',batch_size,'_test',test_n)); dir.create(checkpoint,recursive=TRUE,showWarnings=FALSE); stopifnot(dir.exists(checkpoint))
  copy <- function(sql,path,format='PARQUET') {tmp <- paste0(path,'.partial'); unlink(tmp); run(paste0('COPY (',sql,') TO ',q(tmp),if(format=='PARQUET') ' (FORMAT PARQUET, COMPRESSION ZSTD)' else ' (FORMAT CSV, HEADER TRUE)')); if(!file.rename(tmp,path)) stop('Cannot publish ',path)}
  export <- function(sql,n) copy(sql,file.path(out,'csv',paste0(n,'.csv')),'CSV')
  stats <- "count(*) AS n, count(*) FILTER (WHERE isfinite(estimate)) AS n_valid, count(*) FILTER (WHERE isfinite(estimate) AND estimate<>0) AS n_selected, count(*) FILTER (WHERE isfinite(estimate) AND estimate>0) AS n_positive, count(*) FILTER (WHERE isfinite(estimate) AND estimate<0) AS n_negative, sum(estimate) FILTER (WHERE isfinite(estimate)) AS signed_sum, sum(abs(estimate)) FILTER (WHERE isfinite(estimate)) AS abs_sum, sum(estimate*estimate) FILTER (WHERE isfinite(estimate)) AS square_sum, max(abs(estimate)) FILTER (WHERE isfinite(estimate)) AS max_abs, count(*) FILTER (WHERE isfinite(bootstrap_se)) AS n_se, sum(bootstrap_se) FILTER (WHERE isfinite(bootstrap_se)) AS se_sum, count(*) FILTER (WHERE isfinite(bootstrap_selection_frequency)) AS n_boot, sum(bootstrap_selection_frequency) FILTER (WHERE isfinite(bootstrap_selection_frequency)) AS boot_sum, count(*) FILTER (WHERE isfinite(bootstrap_selection_frequency) AND bootstrap_selection_frequency>=0.8) AS n_stable, max(lag) FILTER (WHERE isfinite(estimate) AND estimate<>0) AS max_lag"
  sums <- c('n','n_valid','n_selected','n_positive','n_negative','signed_sum','abs_sum','square_sum','n_se','se_sum','n_boot','boot_sum','n_stable')
  roll <- paste(c(paste0('sum(coalesce(',sums,',0)) AS ',sums),'max(max_abs) AS max_abs','max(max_lag) AS max_lag'),collapse=', ')
  div <- function(a,b) paste0('(',a,') / nullif((',b,'),0)')
  metric_expr <- c(selection_rate=div('n_selected','n_valid'),mean_estimate=div('signed_sum','n_valid'),mean_abs=div('abs_sum','n_valid'),mean_abs_selected=div('abs_sum','n_selected'),positive_rate=div('n_positive','n_valid'),negative_rate=div('n_negative','n_valid'),mean_se=div('se_sum','n_se'),mean_boot=div('boot_sum','n_boot'),stable_rate=div('n_stable','n_boot'))
  with_metrics <- function(sql) paste0('SELECT *, ',paste(paste0(metric_expr,' AS ',names(metric_expr)),collapse=', '),' FROM (',sql,')')
  suffix <- c('mv_arx','uv_arx','mv_arx_neighbor','uv_arx_neighbor'); audits <- list(); wp <- lp <- character()
  for(s in c('Winter','Summer')) for(i in seq_along(methods)) {
    m <- methods[i]; path <- file.path(root,tolower(s),paste0('coefficients_',suffix[i],'.parquet')); stopifnot(file.exists(path)); src <- scan(path)
    message('Processing ',s,' / ',m)
    ids <- get(paste0('SELECT DISTINCT loc_id FROM ',src,' ORDER BY loc_id'))$loc_id; stopifnot(length(ids)>0,!anyNA(ids)); if(test_n>0) ids <- head(ids,test_n)
    # Input fingerprint prevents reuse after source replacement (size/mtime, not a cryptographic hash).
    fi <- file.info(path); tag <- paste(s,suffix[i],fi$size,as.numeric(fi$mtime),sep='_')
    for(k in seq(1,length(ids),by=batch_size)) {
      batch <- ids[k:min(k+batch_size-1,length(ids))]; prefix <- file.path(checkpoint,paste0(tag,'_',k)); wfile <- paste0(prefix,'_window.parquet'); lfile <- paste0(prefix,'_lag.parquet'); afile <- paste0(prefix,'_audit.rds')
      message('  Batch ',k,'-',k+length(batch)-1,' / ',length(ids))
      if(!all(file.exists(c(wfile,lfile,afile)))) {
        unlink(afile)
        base <- paste0('SELECT loc_id,lat,lon,window_id,response,predictor,estimate,bootstrap_se,bootstrap_selection_frequency,B FROM ',src,' WHERE loc_id IN (',paste(q(batch),collapse=','),')')
        a <- get(paste0("SELECT count(*) AS total,count(*) FILTER (WHERE predictor='(Intercept)') AS intercepts,count(*) FILTER (WHERE predictor IS NULL OR response IS NULL OR response NOT IN ('u','v') OR (predictor<>'(Intercept)' AND (NOT regexp_full_match(predictor,'(own|neigh[1-9][0-9]*)_[uv]_lag[0-9]+') OR try_cast(regexp_extract(predictor,'lag([0-9]+)$',1) AS INTEGER) NOT BETWEEN 1 AND 48))) AS invalid,count(*) FILTER (WHERE B IS NULL OR B<>100) AS wrong_B FROM (",base,")"))
        stopifnot(as.numeric(a$invalid)==0,as.numeric(a$wrong_B)==0,as.numeric(a$total)>0)
        classified <- paste0("SELECT *, CASE WHEN starts_with(predictor,'own_') THEN 'Own ' ELSE 'Neighbor ' END || upper(response || regexp_extract(predictor,'_([uv])_lag[0-9]+$',1)) AS grp, cast(regexp_extract(predictor,'lag([0-9]+)$',1) AS INTEGER) AS lag FROM (",base,") WHERE predictor<>'(Intercept)'")
        # DuckDB can spill intermediate aggregation state to shared temporary storage.
        # Aggregate windows and lags separately to avoid a huge window-by-lag intermediate.
        for(level in c('window','lag')) {
          message('    Aggregating ',level)
          keys <- if(level=='window') 'loc_id,lat,lon,window_id,grp' else 'lag,grp'
          dest <- if(level=='window') wfile else lfile
          sql <- paste0('SELECT ',q(s),' AS Season,',q(m),' AS method,',keys,',',stats,' FROM (',classified,') GROUP BY ',keys)
          copy(sql,dest); count <- get(paste0('SELECT sum(n) AS n FROM ',scan(dest)))$n
          stopifnot(as.numeric(count)==as.numeric(a$total)-as.numeric(a$intercepts))
        }
        a <- mutate(a,Season=s,method=m); saveRDS(a,paste0(afile,'.partial')); stopifnot(file.rename(paste0(afile,'.partial'),afile))
      } else message('    Reusing completed checkpoint')
      audits[[length(audits)+1]] <- readRDS(afile); wp <- c(wp,wfile); lp <- c(lp,lfile); gc()
    }
  }
  audit <- bind_rows(audits) %>% group_by(Season,method) %>% summarise(across(c(total,intercepts,invalid,wrong_B),~sum(as.numeric(.x))),.groups='drop'); write_csv(audit,file.path(out,'audit','coefficient_counts.csv')); if(test_n==0) stopifnot(sum(audit$total)==20056786176)
  message('Aggregating checkpoint summaries')
  wsrc <- scans(wp); lsrc <- scans(lp)
  agg <- function(src,keys) paste0('SELECT ',keys,',',roll,' FROM ',src,' GROUP BY ',keys)
  l <- get(agg(lsrc,'Season,method,lag,grp')) %>% mutate(across(all_of(sums),as.numeric)); metrics <- function(z) mutate(z,selection_rate=ratio(n_selected,n_valid),mean_estimate=ratio(signed_sum,n_valid),mean_abs=ratio(abs_sum,n_valid),mean_abs_selected=ratio(abs_sum,n_selected),positive_rate=ratio(n_positive,n_valid),negative_rate=ratio(n_negative,n_valid),mean_se=ratio(se_sum,n_se),mean_boot=ratio(boot_sum,n_boot),stable_rate=ratio(n_stable,n_boot))
  write(metrics(l),'lag_profiles'); export(with_metrics(agg(wsrc,'Season,method,grp')),'regional_coefficient_groups'); export(with_metrics(agg(wsrc,'Season,method,loc_id,lat,lon,grp')),'location_coefficient_groups')
  # Conditional aggregation replaces the large R pivot_wider.
  groups <- c('Own UU','Own UV','Own VU','Own VV','Neighbor UU','Neighbor UV','Neighbor VU','Neighbor VV'); short <- c('uu','uv','vu','vv','nuu','nuv','nvu','nvv')
  wide <- unlist(lapply(c('abs_sum','n_valid','n_selected','n_boot','n_stable'),function(v) paste0('max(',v,') FILTER (WHERE grp=',q(groups),') AS ',v,'_',short)))
  keys <- c('Season','method','loc_id','lat','lon'); keystr <- paste(keys,collapse=','); wk <- paste0(keystr,',window_id')
  own <- 'uu+uv+vu+vv'; neigh <- 'nuu+nuv+nvu+nvv'
  expr <- c(own_mass=own,own_same_mass='uu+vv',own_cross_mass='uv+vu',cross_index=div('uv+vu',own),v_to_u=div('uv','uu+uv'),u_to_v=div('vu','vv+vu'),asymmetry=paste0(div('uv','uu+uv'),'-',div('vu','vv+vu')),neighbor_mass=neigh,neighbor_index=div(neigh,paste(own,neigh,sep='+')),neighbor_u=div('nuu+nuv','uu+uv+nuu+nuv'),neighbor_v=div('nvu+nvv','vu+vv+nvu+nvv'),neighbor_cross=div('nuv+nvu',neigh),cross_selected_v_to_u='CASE WHEN n_valid_uv>0 THEN n_selected_uv>0 END',cross_selected_u_to_v='CASE WHEN n_valid_vu>0 THEN n_selected_vu>0 END',cross_stable_v_to_u='CASE WHEN n_boot_uv>0 THEN n_stable_uv>0 END',cross_stable_u_to_v='CASE WHEN n_boot_vu>0 THEN n_stable_vu>0 END',neighbor_mass_per_candidate=div(neigh,'n_valid_nuu+n_valid_nuv+n_valid_nvu+n_valid_nvv'))
  measures <- names(expr); ip <- character()
  for(j in seq_along(wp)) {
    message('  Window indices batch ',j,' / ',length(wp)); dest <- file.path(spill,paste0('indices_',j,'.parquet'))
    sql <- paste0('SELECT ',wk,',',paste(paste0(expr,' AS ',measures),collapse=','),' FROM (SELECT *,',paste(paste0('abs_sum_',short,' AS ',short),collapse=','),' FROM (SELECT ',wk,',',paste(wide,collapse=','),' FROM ',scan(wp[j]),' GROUP BY ',wk,'))')
    copy(sql,dest); ip <- c(ip,dest)
  }
  ixsrc <- scans(ip); export(paste0('SELECT * FROM ',ixsrc),'window_dependence')
  avg <- paste(paste0('avg(CAST(',measures,' AS DOUBLE)) AS ',measures),collapse=',')
  loc <- get(paste0('SELECT ',keystr,',count(*) AS n_windows,',avg,' FROM ',ixsrc,' GROUP BY ',keystr)); write(loc,'location_dependence')
  temporal <- get(paste0('SELECT Season,method,window_id,count(*) AS n_locations,',avg,' FROM ',ixsrc,' GROUP BY Season,method,window_id')); write(temporal,'temporal_dependence')
  regional <- loc %>% group_by(Season,method) %>% summarise(n_locations=n(),across(all_of(measures),mn),.groups='drop'); write(regional,'regional_dependence')
  writeLines(knitr::kable(regional %>% select(Season,method,n_locations,cross_index,v_to_u,u_to_v,asymmetry,neighbor_index,neighbor_cross),format='latex',digits=3),file.path(out,'tex','regional_dependence.tex'))
  seasonal <- loc %>% select(all_of(keys),all_of(measures)) %>% pivot_wider(id_cols=c(method,loc_id,lat,lon),names_from=Season,values_from=all_of(measures)); write(seasonal,'seasonal_dependence')
  message('Residual dependence')
  rsrc <- scan(file.path(input,'residual_diagnostics_both_seasons.parquet')); join_keys <- 'Season,method,loc_id,window_id'
  for(src in c(rsrc,ixsrc)) stopifnot(nrow(get(paste0('SELECT 1 FROM ',src,' GROUP BY ',join_keys,' HAVING count(*)>1 LIMIT 1')))==0)
  rr <- get(paste0('SELECT i.Season,i.method,i.loc_id,count(*) AS n_matched,avg(r.res_cor_uv) FILTER (WHERE isfinite(r.res_cor_uv)) AS mean_signed_cor,avg(abs(r.res_cor_uv)) FILTER (WHERE isfinite(r.res_cor_uv)) AS mean_abs_cor,median(abs(r.res_cor_uv)) FILTER (WHERE isfinite(r.res_cor_uv)) AS median_abs_cor,100*avg(CAST(abs(r.res_cor_uv)>.3 AS DOUBLE)) FILTER (WHERE isfinite(r.res_cor_uv)) AS pct_abs_gt_03,100*avg(CAST(abs(r.res_cor_uv)>.5 AS DOUBLE)) FILTER (WHERE isfinite(r.res_cor_uv)) AS pct_abs_gt_05,avg(i.cross_index) FILTER (WHERE isfinite(r.res_cor_uv)) AS matched_cross_index FROM ',ixsrc,' i JOIN ',rsrc,' r USING(',join_keys,') GROUP BY i.Season,i.method,i.loc_id')); write(rr,'residual_dependence')
  loc <- left_join(loc,rr,by=c('Season','method','loc_id')); write(loc,'coefficient_residual_dependence')
  message('Matched forecast dependence')
  # Matched forecasts: compare only common keys and matching actuals, component-wise.
  fsrc <- paste0('read_parquet(',q(file.path(input,'hourly_forecasts_both_seasons.parquet')),')')
  pairs <- list(c(2,1),c(4,3),c(1,3),c(2,4)); perf <- list()
  for(s in c('Winter','Summer')) for(pair in pairs){
    message('  Forecast comparison ',s,' / ',paste(pair,collapse='-'))
    a<-methods[pair[1]]; b<-methods[pair[2]]
    for(comp in c('u','v')){
      actual<-paste0('actual_',comp); pred<-paste0('pred_',comp)
      sub <- function(m) paste0('SELECT loc_id,window_id,horizon,',actual,' AS y,',pred,' AS f FROM ',fsrc,' WHERE Season=',q(s),' AND method=',q(m),if(test_n>0) paste0(' AND loc_id IN (',paste(q(unique(loc$loc_id[loc$Season==s & loc$method==m])),collapse=','),')') else '')
      sql<-paste0('SELECT a.loc_id,count(*) AS n_matched,sqrt(avg(power(a.y-a.f,2))) AS rmse_a,sqrt(avg(power(b.y-b.f,2))) AS rmse_b FROM (',sub(a),') a JOIN (',sub(b),') b USING(loc_id,window_id,horizon) WHERE isfinite(a.y) AND isfinite(b.y) AND isfinite(a.f) AND isfinite(b.f) AND abs(a.y-b.y)<=1e-7 GROUP BY a.loc_id')
      z<-dbGetQuery(con,sql) %>% mutate(Season=s,method=b,baseline=a,component=comp,comparison=if(pair[1]>pair[2]) 'Joint estimation' else 'Neighbor augmentation',improvement=100*(1-ratio(rmse_b,rmse_a)))
      perf[[length(perf)+1]]<-z
    }
  }
  perf<-bind_rows(perf) %>% inner_join(loc,by=c('Season','method','loc_id')); write(perf,'matched_forecast_dependence')
  plot_results(loc, temporal, metrics(l), perf, out)
  writeLines(c('Batched SQL aggregation; checkpoints on shared storage.','Descriptive fitted coefficient mass, not variance explained or independence tests.','Raw coefficients, not standardized: training SDs not saved in coefficient file.','Zero estimates retained; intercept excluded; missing bootstrap values excluded from denominators.','Window indices averaged equally within location; regional indices averaged equally across locations.','Lag/group summaries pool coefficient records, weighting windows and neighbor counts accordingly.','Neighbor index is local to each target/window, not a globally identified spatial edge.','Forecast comparisons use matched keys and actual tolerance 1e-7; pooled RMSE over all horizons.','Overlapping windows and spatial dependence preclude naive independent inference.'),file.path(out,'audit','methodology.txt'))
  message('Coefficient dependence analysis complete: ',out)
}
if (Sys.getenv("PLOT_ONLY", "TRUE") == "TRUE") {
  read_summary <- function(n) read_csv(file.path(out, "csv", paste0(n, ".csv")), show_col_types = FALSE)
  plot_results(read_summary("coefficient_residual_dependence"), read_summary("temporal_dependence"), read_summary("lag_profiles"), read_summary("matched_forecast_dependence"), out)
} else main()
