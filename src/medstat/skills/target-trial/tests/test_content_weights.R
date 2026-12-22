#!/usr/bin/env Rscript
# Synthetic native-render regression: protocol time labels and percentiles.
args <- commandArgs(FALSE);me <- sub('^--file=','',args[grep('^--file=',args)][1L])
root <- normalizePath(file.path(dirname(me),'..','..','..'))
source(file.path(root,'skills','_shared','scripts','render_md.R'))
source(file.path(root,'skills','_shared','scripts','content_gate.R'))
source(file.path(root,'skills','target-trial','scripts','tte_report.R'))
for(unit in c('', 'days')) {
  out <- tempfile('target-trial-content-');dir.create(out)
  for(sub in c('figures','tables','qc'))dir.create(file.path(out,sub))
  meta <- jsonlite::toJSON(list(day_start=list(label='Decision day',unit=unit,scale=1)),auto_unbox=TRUE)
  ms_content_init(list('var-meta'=meta,labels='day_start=Decision day'), 'target-trial',out,'')
  utils::write.csv(data.frame(stage='analysed',n_remaining=100),file.path(out,'tables','synthetic_case_flow.csv'),row.names=FALSE)
  values <- data.frame(decision_time=0:3,weight_p99=c(2,3,4,5),weight_p99_trunc=c(2,2.5,3,3.5),
    weight_p1=c(.5,.4,.3,.2),weight_p1_trunc=c(.5,.45,.4,.35),
    weight_median=c(1,1.1,1.2,1.3),weight_median_trunc=c(1,1.05,1.1,1.15))
  frozen <- serialize(values,NULL)
  draw <- tt_fig_weights(values,1,99,'days',time_variable='day_start')
  tt_render_figure(file.path(out,'figures','weights_by_time.png'),
    file.path(out,'figures','weights_by_time.pdf'),draw)
  ms_content_finish()
  report <- jsonlite::read_json(file.path(out,'qc','content_gate.json'),simplifyVector=FALSE)
  stopifnot(identical(frozen,serialize(values,NULL)),length(report$artifacts)==2L)
  for(row in report$artifacts) {
    for(rule in c('FT-F01','FT-F02','FT-F03','FT-F05','FT-F07'))
      stopifnot(identical(row$checks[[rule]]$status,'pass'))
    for(rule in c('FT-F04','FT-F06'))stopifnot(identical(row$checks[[rule]]$status,'blocked'))
    stopifnot(!isTRUE(row$submission_eligible))
  }
}
cat('PASS: synthetic weight PNG/PDF labels and fallback units; unchanged values; unresolved family stays blocked\n')
