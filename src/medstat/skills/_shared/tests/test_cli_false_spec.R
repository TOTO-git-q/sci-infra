#!/usr/bin/env Rscript
# Evaluate the actual module-local normalizers, preserving explicit CLI presence.
a<-commandArgs(FALSE);me<-sub('^--file=','',a[grep('^--file=',a)][1L])
root<-Sys.getenv('MEDSTAT_REVIEW_SOURCE',normalizePath(file.path(dirname(me),'..','..','..')))
root <- file.path(root,"skills")
files<-list.files(root,pattern='^run_.*\\.R$',recursive=TRUE,full.names=TRUE)
n<-0L;modules<-0L
for(file in files){
 expr<-parse(file);env<-new.env(parent=globalenv());names<-vapply(expr,function(x)if(is.call(x)&&identical(x[[1]],as.name('<-'))&&is.symbol(x[[2]]))as.character(x[[2]])else'',character(1))
 if(!'.ms_cli_finalize'%in%names)next
 for(name in c('.ms_cli_bool','.ms_cli_finalize','.ms_public_cli'))eval(expr[[which(names==name)[1]]],env)
 body<-body(env$.ms_cli_finalize);flags<-eval(body[[2]][[3]],env)
 # The actual script must call finalization after the top-level spec merge.
 calls<-vapply(expr,function(x)paste(deparse(x),collapse=' '),character(1));fin<-which(grepl('^opt <- .ms_cli_finalize\\(opt\\)',calls));merges<-which(grepl('opt <- utils::modifyList',calls,fixed=TRUE))
 stopifnot(length(fin)==1,all(merges<fin),any(merges<fin))
 for(flag in flags){
  cli<-env$.ms_public_cli(setNames(list('false'),flag));if(!identical(cli[[flag]],'false'))stop(paste(file,flag,'explicit false lost'));stopifnot(identical(cli[[flag]],'false'))
  opt<-env$.ms_cli_finalize(utils::modifyList(setNames(list('TRUE'),flag),cli));stopifnot(is.null(opt[[flag]]));n<-n+1L
  no_override<-flag=='force' && grepl('MS_QC_OVERRIDE_UNSUPPORTED',paste(deparse(body),collapse=' '),fixed=TRUE)
  cli<-env$.ms_public_cli(setNames(list('true'),flag));opt<-try(env$.ms_cli_finalize(utils::modifyList(setNames(list('FALSE'),flag),cli)),silent=TRUE)
  if(no_override)stopifnot(inherits(opt,'try-error'))else stopifnot(identical(opt[[flag]],'TRUE'));n<-n+1L
  opt<-try(env$.ms_cli_finalize(utils::modifyList(setNames(list('TRUE'),flag),env$.ms_public_cli(list()))),silent=TRUE)
  if(no_override)stopifnot(inherits(opt,'try-error'))else stopifnot(identical(opt[[flag]],'TRUE'));n<-n+1L
 }
 modules<-modules+1L
}
stopifnot(modules==25L);cat(sprintf('PASS %d boolean precedence checks across %d actual module normalizers\n',n,modules))
# Drive DiD's real parser/spec reader and top-level merge, stopping immediately
# after option resolution so this unit control does not create analysis outputs.
file<-file.path(root,'did-analysis/scripts/run_did.R');expr<-parse(file)
for(value in c('false','true')){
 spec<-tempfile(fileext='.yaml');writeLines(c('force: true','event_study: true'),spec)
 args<-c('--spec',spec,'--force',value,'--event-study',value);env<-new.env(parent=globalenv())
 env$commandArgs<-function(trailingOnly=FALSE)if(trailingOnly)args else c('R',paste0('--file=',file),args)
 for(x in expr){eval(x,env);if(identical(x,quote(opt <- .ms_cli_finalize(opt))))break}
 stopifnot(identical(!is.null(env$opt$force),value=='true'),identical(!is.null(env$opt[['event-study']]),value=='true'));unlink(spec)
}
cat('PASS: actual DiD YAML merge preserves explicit false and true\n')
