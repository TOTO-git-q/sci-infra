#!/usr/bin/env Rscript
# Real fitted MI response coding and zero-weight denominator regression.
a <- commandArgs(FALSE); me <- sub('^--file=', '', a[grep('^--file=',a)][1L])
root <- Sys.getenv('MEDSTAT_REVIEW_SOURCE', normalizePath(file.path(dirname(me),'..','..','..')))
root <- file.path(root,"skills")
shared <- file.path(root,'_shared','scripts')
for(f in c('run_record.R','survey_design.R','effect_table.R','mi_existing.R')) source(file.path(shared,f))
source(file.path(root,'assoc-workflow','scripts','assoc_core.R'))
base <- Sys.getenv('MEDSTAT_REVIEW_BASELINE')
old <- if(nzchar(base)) { e<-new.env(parent=globalenv());sys.source(file.path(base,'skills/_shared/scripts/mi_existing.R'),e);e } else NULL
out <- Sys.getenv('MEDSTAT_REVIEW_OUTPUT',tempfile('review1134-'));stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
n <- 0L;check<-function(ok,label){stopifnot(isTRUE(ok));n<<-n+1L;cat('PASS:',label,'\n')}
set.seed(1134)
d <- data.frame(x=rnorm(120),age=runif(120,30,70),time=rexp(120)+.1,status=rep(c(1L,1L,1L,2L),30),binary=rep(c(0L,0L,1L),40),w=rep(c(0,1,2,1,1,1),20),group=rep(c("a","b"),each=60))
sets <- lapply(1:3,function(i){z<-d;z$x<-z$x+i*.01;z})
run_assoc <- function(model,sets,env=globalenv(),name=model){
 dest<-file.path(out,name);dir.create(file.path(dest,'tables'),recursive=TRUE);ms_run_stop();ms_run_start(dest,'test','assoc-workflow')
 opts<-list(exposure='x',outcome='y',model=model,time=if(model=='cox')'time'else NULL,model3='age')
 c<-list(opt=opts,sets=sets,mi=list(levels=1:3,n_by_imputation=rep(120,3)),weighted=FALSE,alpha=.05,out=dest,prefix='test')
 result<-env$.mi_assoc(c);flow<-read.csv(file.path(dest,'tables/test_case_flow.csv'));tab<-read.csv(file.path(dest,'tables/test_model_progression.csv'))
 ms_run_stop();list(result=result,flow=flow,table=tab)
}
for(model in c('cox','logistic')){
 ss<-lapply(sets,function(z){z$y<-if(model=='cox')z$status else factor(ifelse(z$binary==1,'present','absent'),levels=c('absent','present'));z})
 z<-run_assoc(model,ss);expected<-if(model=='cox')30 else 40
 check(all(z$result$counts$n_events==expected),paste(model,'actual fitted coding supplies correct events'))
 check(all(z$table$n_events==expected),paste(model,'canonical effect table event metadata correct'))
 check(all(z$flow$n_events[z$flow$stage=='analysed']==expected),paste(model,'case flow event metadata correct'))
 if(!is.null(old)){
  prev<-run_assoc(model,ss,old,paste0(model,'-old'))
  check(any(prev$table$n_events!=expected),paste(model,'baseline bug reproduced'))
  keep<-setdiff(names(z$table),'n_events');check(identical(z$table[keep],prev$table[keep]),paste(model,'all other canonical fields and estimates exactly unchanged'))
 }
}
ss<-lapply(sets,function(z){z$y<-z$binary;z});z<-run_assoc('logistic',ss,name='binary01');check(all(z$table$n_events==40),'ordinary numeric 0/1 still correct')
ss<-lapply(sets,function(z){z$y<-rep(c(.2,.8),60);z});check(inherits(try(run_assoc('logistic',ss,name='fractional'),silent=TRUE),'try-error'),'fractional binomial outcome is refused for individual event counts')
ss<-lapply(sets,function(z){z$y<-factor(rep(c('a','b','c'),40));z});check(inherits(try(run_assoc('logistic',ss,name='threelevels'),silent=TRUE),'try-error'),'three-level outcome is refused')
run_table<-function(env=globalenv(),name='weighted',strata=NULL){
 dest<-file.path(out,name);dir.create(file.path(dest,'tables'),recursive=TRUE);ms_run_stop();ms_run_start(dest,'test','baseline-table')
 c<-list(opt=list(vars='x',weights='w',strata=strata),sets=sets,mi=list(levels=1:3,n_by_imputation=rep(120,3)),weighted=TRUE,alpha=.05,out=dest,prefix='test')
 res<-env$.mi_baseline(c);pooled<-read.csv(file.path(dest,'tables/test_mi_pooling.csv'));flow<-read.csv(file.path(dest,'tables/test_case_flow.csv'));ms_run_stop();list(result=res,pooled=pooled,flow=flow)
}
z<-run_table();check(all(z$result$counts$n_unweighted==100),'Table1 counts only nonzero sampling weights')
check(all(z$pooled$n_unweighted==100),'Table1 pooling metadata uses nonzero-weight denominator')
check(all(z$flow$n_remaining[z$flow$stage=='analysed']==100),'Table1 analysed flow excludes zero weights')
check(all(z$flow$n_remaining[z$flow$stage=='input']==120),'Table1 input population is retained')
zg<-run_table(name='weighted-groups',strata='group')
check(identical(zg$pooled$n_unweighted,c(100L,50L,50L)), 'with strata: overall and group nonzero counts')
check(identical(zg$pooled$estimate[1],z$pooled$estimate[1]), 'with/without strata overall estimate identical')
if(!is.null(old)){
 check(inherits(try(run_table(old,'old-no-strata'),silent=TRUE),'try-error'),'baseline absent-strata empty grp_ crash reproduced')
 prev<-run_table(old,'weighted-old',strata='group');check(identical(prev$pooled$n_unweighted,c(120L,60L,60L)),'baseline zero-weight bug reproduced')
 keep<-setdiff(names(zg$pooled),'n_unweighted');check(identical(zg$pooled[keep],prev$pooled[keep]),'weighted mean/variance/df/CI/P unchanged exactly')
}
cat(sprintf('PASS %d / FAIL 0\n',n))
