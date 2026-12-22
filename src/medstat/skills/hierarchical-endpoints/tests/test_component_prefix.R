#!/usr/bin/env Rscript
# The canonical table and formatted component table must have disjoint names.
a<-commandArgs(FALSE);me<-sub('^--file=','',a[grep('^--file=',a)][1L]);runner<-normalizePath(file.path(dirname(me),'..','scripts','run_hce.R'))
rscript<-Sys.getenv('MEDSTAT_TEST_RSCRIPT',file.path(R.home('bin'),'Rscript'))
out<-Sys.getenv('MEDSTAT_HCE_PREFIX_OUTPUT',tempfile('hce-component-prefix-'));stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
set.seed(1134);d<-data.frame(arm=rep(c('A','B'),each=80),Y_1=rbinom(160,1,.55),Y_2=rbinom(160,1,.45),Y_3=rbinom(160,1,.5))
write.csv(d,file.path(out,'synthetic.csv'),row.names=FALSE);writeLines(c('A: Experimental therapy','B: Standard care','treatment: Experimental therapy','control: Standard care'),file.path(out,'labels.yaml'))
args<-c('--analysis','win-ratio','--input',file.path(out,'synthetic.csv'),'--labels',file.path(out,'labels.yaml'),'--arm-col','arm','--treat-level','A','--control-level','B','--components',paste(sprintf('name=Endpoint %d,type=binary,col=Y_%d,direction=higher-better',1:3,1:3),collapse=';'),'--hierarchy-source','clinical-severity','--prespecified','true','--tie-break-at-level','next-level','--seed','1134')
run<-function(script,name){dest<-file.path(out,name);log<-suppressWarnings(system2(rscript,shQuote(c(script,args,'--outdir',dest,'--prefix','trial_component')),stdout=TRUE,stderr=TRUE));writeLines(log,file.path(out,paste0(name,'.log')));stopifnot(is.null(attr(log,'status')));dest}
new<-run(runner,'candidate');canonical<-file.path(new,'tables/trial_component_effects.csv');formatted<-file.path(new,'tables/trial_component_component_summary.csv')
stopifnot(file.exists(canonical),file.exists(formatted),!file.exists(file.path(new,'tables/trial_component_component_effects.csv')))
stopifnot(all(c('analysis_id','estimate','ci_low','ci_high','n_unweighted')%in%names(read.csv(canonical))))
validator<-normalizePath(file.path(dirname(me),'..','..','_shared','scripts','validate_effect_table_cli.R'));result<-system2(rscript,shQuote(c(validator,canonical)),stdout=TRUE,stderr=TRUE);stopifnot(is.null(attr(result,'status')))
base<-Sys.getenv('MEDSTAT_REVIEW_BASELINE');if(nzchar(base)){
 old<-run(file.path(base,'skills/hierarchical-endpoints/scripts/run_hce.R'),'baseline')
 same<-function(a,b)identical(readBin(a,'raw',1e8),readBin(b,'raw',1e8))
 stopifnot(same(canonical,file.path(old,'tables/trial_component_effects.csv')))
 stopifnot(same(formatted,file.path(old,'tables/trial_component_component_effects.csv')))
 cat('PASS: original canonical and formatted CSV bytes unchanged; only formatted filename changed\n')
}
cat('PASS: trial_component prefix retains validated canonical table and distinct formatted component summary\n')
