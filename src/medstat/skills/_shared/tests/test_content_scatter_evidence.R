#!/usr/bin/env Rscript
# Synthetic display only: point error bars must not certify fitted-line bands.
a <- commandArgs(FALSE); here <- dirname(normalizePath(sub('^--file=', '', a[grep('^--file=', a)][1])))
`%||%` <- function(a,b) if(is.null(a)||!length(a)) b else a
source(file.path(here,'..','scripts','content_gate.R'))
root <- tempfile('scatter-evidence-'); dir.create(root);dir.create(file.path(root,'figures'))
meta <- '{"x":{"label":"Exposure","unit":"mg/L","scale":1},"y":{"label":"Outcome","unit":"","scale":1}}'
ms_content_init(list(exposure='x',outcome='y',labels='x=Exposure;y=Outcome','var-meta'=meta),'mendelian-randomization',root,'test')
d <- data.frame(x=1:5,y=2:6,low=1:5,high=3:7)
g <- ggplot2::ggplot(d,ggplot2::aes(x,y))+ggplot2::geom_point()+ggplot2::geom_errorbar(ggplot2::aes(ymin=low,ymax=high))+ggplot2::labs(x='Exposure (mg/L)',y='Outcome')
attr(g$layers[[2]],'medstat_confidence_interval') <- 'bounds'
ms_content_ggsave(file.path(root,'figures/points.png'),g,width=6,height=4,dpi=100,variables=c('x','y'))
gline <- g+ggplot2::geom_abline(intercept=1,slope=1)
ms_content_ggsave(file.path(root,'figures/line.png'),gline,width=6,height=4,dpi=100,variables=c('x','y'))
gband <- gline+ggplot2::geom_ribbon(ggplot2::aes(ymin=low,ymax=high),alpha=.15)
ms_content_ggsave(file.path(root,'figures/band.png'),gband,width=6,height=4,dpi=100,variables=c('x','y'))
p <- .ms_content_state$plots
stopifnot(identical(p[['figures/points']]$estimate_line_drawn,FALSE),identical(p[['figures/line']]$estimate_line_drawn,TRUE),identical(p[['figures/band']]$estimate_line_drawn,TRUE))
stopifnot(!'GeomRibbon' %in% unlist(p[['figures/line']]$interval_geoms),'GeomRibbon' %in% unlist(p[['figures/band']]$interval_geoms))
stopifnot(all(file.exists(file.path(root,'figures',paste0(rep(c('points','line','band'),each=2),c('.png','.pdf'))))))
cat('PASS: 3 real scatter PNG/PDF pairs; points, estimate lines and bands distinguished without fitting\n')
