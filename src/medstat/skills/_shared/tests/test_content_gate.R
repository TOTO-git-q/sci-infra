#!/usr/bin/env Rscript
# Shared metadata is data-only, closed, and independent of statistical fitting.
a <- commandArgs(FALSE); me <- sub('^--file=','',a[grep('^--file=',a)][1L])
shared <- normalizePath(file.path(dirname(me),'..','scripts'))
source(file.path(shared,'render_md.R')); source(file.path(shared,'content_gate.R'))
out <- tempfile('medstat-content-unit-');dir.create(out)
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),'try-error'))
# Conflicting label switches must fail before a nonexistent file is opened.
conflict <- tryCatch(ms_content_init(list(labels='x=Exposure',
  'labels-file'=file.path(out,'does-not-exist.csv')),'assoc-workflow',out,'test'),
  error=function(e) conditionMessage(e))
stopifnot(is.character(conflict),grepl('^MS_INVALID_PARAMETER:',conflict),
          grepl('not both',conflict,fixed=TRUE))
meta <- '{"exposure":{"label":"Exposure marker","unit":"mg/L","scale":5}}'
ms_content_init(list('var-meta'=meta,labels='exposure=Exposure marker',exposure='exposure'),'rcs-analysis',out,'test')
stopifnot(identical(.ms_content_state$variables,'exposure'),isTRUE(.ms_content_state$supplied),
          identical(ms_content_label('exposure',TRUE),'Exposure marker (per 5 mg/L)'))
for (invalid in c('{"x":{"label":"X","unit":"mg","scale":0}}',
 '{"x":{"label":"X","unit":"mg","scale":true}}',
 '{"x":{"label":"X","unit":"","scale":5}}',
 '{"x":{"label":"X","unit":"mg","scale":1,"unknown":true}}'))
 bad(ms_content_init(list('var-meta'=invalid),'rcs-analysis',out,'test'))
bad(ms_content_init(list('var-meta'=meta,labels='exposure=Wrong'),'rcs-analysis',out,'test'))
ms_content_init(list(exposure='raw_exposure'),'rcs-analysis',out,'test')
stopifnot(!.ms_content_state$supplied,identical(.ms_content_state$variables,'raw_exposure'))
stopifnot(identical(.ms_content_state$reader_headers,list()))
# Export formatter gold only when explicitly requested by the Python parity test.
p <- c(0,.00001,.0001,.00099,.001,.0099,.01,.024,.26,.99,1,NA_real_)
if(nzchar(Sys.getenv('MEDSTAT_FORMATTER_GOLD',''))) {
 gold <- lapply(c('generic','ama','jama','nejm','lancet'),function(style)
   list(style=style,p=as.list(p),formatted=as.list(format_p(p,style))))
 jsonlite::write_json(gold,Sys.getenv('MEDSTAT_FORMATTER_GOLD'),auto_unbox=TRUE,null='null',na='null',digits=NA)
}
cat('PASS: M09 shared metadata validation and unit semantics\n')

# A stochastic drawing primitive may consume RNG once in the original save.
# The added PDF preview and geometry inspection must add no RNG consumption.
if(requireNamespace("ggplot2",quietly=TRUE)) {
  ms_content_init(list("var-meta"='{"x":{"label":"Exposure","unit":"","scale":1}}',
    labels="x=Exposure",exposure="x"),"quantile-regression",out,"randomness")
  g <- ggplot2::ggplot(data.frame(x=seq_len(8),y=seq_len(8)),ggplot2::aes(x=x,y=y))+
    ggplot2::geom_jitter()+ggplot2::labs(x="Exposure",y="Estimate")
  set.seed(804);ggplot2::ggsave(file.path(out,"legacy.png"),g,width=4,height=3);expected <- .Random.seed
  set.seed(804);ms_content_ggsave(file.path(out,"content.png"),g,width=4,height=3)
  stopifnot(identical(expected,.Random.seed))
}
cat('PASS: extra display inspection preserves original RNG advancement\n')

# Actual native grid primitives are matched to exact aggregate CI endpoints.
expected <- data.frame(low=.1,high=.4)
good <- grid::linesGrob(x=grid::unit(c(.1,.4),"native"),y=grid::unit(.5,"npc"))
reference <- grid::linesGrob(x=grid::unit(.1,"native"),y=grid::unit(c(0,1),"npc"))
border <- grid::polygonGrob(x=grid::unit(c(.1,.4,.4,.1),"native"),y=grid::unit(c(0,0,1,1),"npc"))
g <- grid::grobTree(good,reference,border)
stopifnot(nrow(ms_content_grid_ci_bounds(g,expected))==1L,
          nrow(ms_content_grid_ci_bounds(g,data.frame(low=.11,high=.4)))==0L)
cat("PASS: native grid CI matches exact endpoints and rejects references/borders\n")
# Only explicitly identified confidence segments can establish CI evidence.
if(requireNamespace("ggplot2",quietly=TRUE)) {
  g <- ggplot2::ggplot(data.frame(lo=c(.1,.2),hi=c(.4,.5),y=1:2),ggplot2::aes(x=lo,xend=hi,y=y,yend=y))+
    ggplot2::geom_segment()
  stopifnot(!length(ms_content_interval_layers(g)$intervals))
  attr(g$layers[[1]],"medstat_confidence_interval") <- "horizontal"
  captured <- ms_content_interval_layers(g)
  stopifnot(length(captured$intervals)==1L,identical(captured$geoms,"GeomSegmentConfidenceInterval"))
}
cat("PASS: ordinary segments cannot masquerade as confidence intervals\n")
ms_content_init(list('var-meta'='{"smoke":{"label":"Smoking status","unit":"","scale":1},"status":{"label":"Death","unit":"","scale":1},"age":{"label":"Age","unit":"years","scale":1}}',
 labels='smoke=Smoking status;status=Death;age=Age'), 'missing-data',out,'safe-labels')
stopifnot(identical(ms_content_text(c('smoke','status','Smoking status','Age (years)','Age','age')),
 c('Smoking status','Death','Smoking status','Age (years)','Age (years)','Age (years)')))
cat('PASS: raw variable names cannot corrupt already readable labels or duplicate units\n')

# Non-CI shading and one-SE bars must not be promoted to confidence intervals.
if(requireNamespace("ggplot2",quietly=TRUE)) {
  df <- data.frame(x=1:3,y=c(2,3,4),lo=c(1,2,3),hi=c(3,4,5),se=c(.1,.2,.3),y1=1:3,y2=2:4)
  g <- ggplot2::ggplot(df,ggplot2::aes(x=x,y=y))
  good <- g+ggplot2::geom_ribbon(ggplot2::aes(ymin=lo,ymax=hi))
  area <- g+ggplot2::geom_ribbon(ggplot2::aes(ymin=pmin(y1,y2),ymax=pmax(y1,y2)))
  se <- g+ggplot2::geom_errorbar(ggplot2::aes(ymin=y-se,ymax=y+se))
  stopifnot(length(ms_content_interval_layers(good)$intervals)==1L,
    !length(ms_content_interval_layers(area)$intervals), !length(ms_content_interval_layers(se)$intervals))
  percent <- g+ggplot2::geom_ribbon(ggplot2::aes(ymin=100*lo,ymax=100*hi))
  stopifnot(length(ms_content_interval_layers(percent)$intervals)==1L)
}
cat("PASS: RMST area and standard-error bars cannot masquerade as confidence intervals\n")
