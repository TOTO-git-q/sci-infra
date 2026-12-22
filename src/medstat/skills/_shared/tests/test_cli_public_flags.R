#!/usr/bin/env Rscript
# Evaluate only module-local function definitions, never run a statistical CLI.
a <- commandArgs(FALSE); me <- sub('^--file=','',a[grep('^--file=',a)][1L])
skills <- normalizePath(file.path(dirname(me),'..','..'))
mods <- list.dirs(skills, recursive=FALSE, full.names=TRUE)
mods <- mods[file.exists(file.path(mods,'SKILL.md')) & dir.exists(file.path(mods,'scripts')) & basename(mods) != 'descriptive-distribution']
count <- 0L
for (mod in mods) {
  candidates <- list.files(file.path(mod,'scripts'),'^run_.*\\.R$',full.names=TRUE)
  candidates <- candidates[vapply(candidates, function(p) any(grepl('.ms_public_cli <-',readLines(p,warn=FALSE),fixed=TRUE)),logical(1))]
  stopifnot(length(candidates)==1L)
  env <- new.env(parent=globalenv())
  code <- parse(candidates)
  for (e in code) if (is.call(e) && identical(e[[1L]],as.name('<-')) &&
      is.symbol(e[[2L]]) && as.character(e[[2L]]) %in% c('.ms_cli_bool','.ms_public_cli')) eval(e,env)
  stopifnot(identical(env$.ms_public_cli(list()),list()),
            !env$.ms_cli_bool('false'),env$.ms_cli_bool('TRUE'),
            inherits(try(env$.ms_cli_bool('maybe'),silent=TRUE),'try-error'))
  stopifnot(is.null(env$.ms_public_cli(list(force='false'))$force))
  if (basename(mod) %in% c('baseline-table','survey-design','dose-response-meta','meta-engine','recurrent-events','sample-size','self-controlled')) {
    env$.ms_public_cli(list(seed='103')); one <- runif(3)
    env$.ms_public_cli(list(seed='103')); stopifnot(identical(one,runif(3)))
    stopifnot(inherits(try(env$.ms_public_cli(list(seed='1.5')),silent=TRUE),'try-error'))
  }
  if (basename(mod)=='rcs-analysis') {
    out <- env$.ms_public_cli(list(exposure='bmi',outcome='death',labels='bmi=Body mass index;death=Death'))
    stopifnot(out[['exposure-label']]=='Body mass index',out[['outcome-label']]=='Death')
    stopifnot(is.null(env$.ms_public_cli(list(robust='false'))$robust))
  }
  if (basename(mod)=='sample-size') {
    stopifnot(env$.ms_public_cli(list(spec='0.95'))$spec=='0.95')
  }
  if (basename(mod)=='target-trial') {
    out <- env$.ms_public_cli(list(spec='synthetic.yml',lang='en',force='false'))
    stopifnot(out$config=='synthetic.yml',is.null(out$spec),is.null(out$force))
    stopifnot(inherits(try(env$.ms_public_cli(list(force='true')),silent=TRUE),'try-error'))
  }
  count <- count+1L
}
stopifnot(count==33L)
source(file.path(skills,'descriptive-distribution/scripts/descdist_core.R'))
source(file.path(skills,'descriptive-distribution/scripts/descdist_cli.R'))
a <- dd_parse_cli(c('--data','synthetic.csv','--outdir','synthetic-out','--lang','en','--force','false','--make-figures'))
stopifnot(a$make_figures=='true',a$lang=='en',dd_spec_from_cli(a)$make_figures)
stopifnot(inherits(try(dd_parse_cli(c('--data','a.csv','--outdir','x','--force')),silent=TRUE),'try-error'))
cat('PASS: 34 public CLI boundaries; defaults, false switches, labels, seed and strict QC guards\n')
