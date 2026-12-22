#!/usr/bin/env Rscript
# Synthetic display-only regression: an extra PDF must not advance analysis RNG.
args <- commandArgs(FALSE); me <- sub('^--file=','',args[grep('^--file=',args)][1L])
root <- normalizePath(file.path(dirname(me),'..','..','..'))
source(file.path(root,'skills','_shared','scripts','render_md.R'))
source(file.path(root,'skills','_shared','scripts','content_gate.R'))
source(file.path(root,'skills','network-meta','scripts','nma_core.R'))
out <- tempfile('medstat-native-display-');dir.create(out);dir.create(file.path(out,'figures'))
ms_content_init(list('var-meta'='{"value":{"label":"Value","unit":"","scale":1}}',
  labels='value=Value'), 'network-meta',out,'native')
drawn <- list()
draw <- function() {
  values <- stats::rnorm(20);drawn[[length(drawn)+1L]] <<- values
  graphics::plot(values,xlab='Value',ylab='Synthetic quantity')
}
attr(draw,'content_variables') <- 'value'
attr(draw,'content_title') <- '';attr(draw,'content_caption') <- ''
set.seed(903);grDevices::png(file.path(out,'legacy.png'));draw();invisible(grDevices::dev.off());expected <- .Random.seed
set.seed(903);answer <- .nma_render_png(file.path(out,'figures','native.png'),width=800,height=600,draw_fn=draw)
stopifnot(isTRUE(answer$ok),identical(expected,.Random.seed),
  file.exists(file.path(out,'figures','native.pdf')),
  length(.ms_content_state$plots)==1L,
  identical(drawn[[2]],drawn[[3]]),
  identical(.ms_content_state$plots[[1]]$variables,list('value')))
cat('PASS: native display PNG/PDF pair preserves the original RNG advancement and identical preview coordinates\n')
