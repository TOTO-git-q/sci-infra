#!/usr/bin/env Rscript
# Synthetic-only regression for an auxiliary continuous-exposure quantile split.
a <- commandArgs(FALSE); here <- dirname(normalizePath(sub('^--file=', '', a[grepl('^--file=',a)])))
root <- normalizePath(file.path(here,'../../..'))
source(file.path(root,'skills/assoc-workflow/scripts/assoc_core.R'))
check <- function(ok,msg) { if(!isTRUE(ok)) stop(msg,call.=FALSE);cat('PASS:',msg,'\n') }
set.seed(20261016)
n <- 600L
x <- sample(c(rep(0,360),seq(.01,3,length.out=240)))
d <- data.frame(x=x,age=rnorm(n,50,8),sex=rep(c(0,1),300))
d$y <- rbinom(n,1,plogis(-1 + .25*d$x + .01*(d$age-50)))
prep <- list(mode='unweighted',data_cc=d)
q <- quantile_grouping(prep,'x')
check(!q$skipped && q$k>=2L && q$k<4L,'60% zero exposure retains every occupied auxiliary group')
check(sum(q$n_unweighted)==n && all(q$n_unweighted>0),'retained groups partition all analysis rows')
check(length(q$cutpoints)==q$k+1L && all(diff(q$cutpoints)>=0) && all(diff(q$cutpoints[-c(1,length(q$cutpoints))])>0),'reported boundaries preserve the zero-width point-mass first group and ordered interior cuts')
check(grepl(sprintf('into %d occupied groups',q$k),q$grouping_note,fixed=TRUE),'merged group count is explicit')
d1 <- d;d1$x <- c(seq(0,.9,length.out=60),rep(1,540))
q1 <- quantile_grouping(list(mode='unweighted',data_cc=d1),'x')
check(q1$skipped && is.null(q1$group),'less than two occupied groups skips only auxiliary analysis')
db <- d;db$x <- rep(c(0,1),c(480,120));qb <- quantile_grouping(list(mode='unweighted',data_cc=db),'x')
check(qb$skipped,'existing binary auxiliary skip is retained')
qn <- quantile_grouping(list(mode='unweighted',data_cc=data.frame(x=seq_len(n))),'x')
check(qn$k==4L && identical(as.numeric(qn$cutpoints),as.numeric(quantile(seq_len(n),seq(0,1,.25)))),'ordinary quartile boundaries are unchanged')
# Exercise the report's unweighted and survey branches with the same synthetic
# grouping decisions; no model fit is needed to check reporting semantics.
source(file.path(root,'skills/_shared/scripts/report_engine.R'))
source(file.path(root,'skills/assoc-workflow/scripts/assoc_report.R'))
source(file.path(root,'skills/assoc-workflow/scripts/assoc_qc.R'))
res <- list(exposure='x',outcome_var='y',outcome_type='logistic',
 effect=list(word='odds ratio'),exposure_type='continuous',design='cross-sectional',
 n_total=n,n_dropped=0L,needed_vars=names(d),alpha=.05,qrule='math',
 trend_score_method='median',models=list(model1=character(),model2='age',model3=c('age','sex')),
 models_rationale=list(model2='demographics',model3='demographics'),
 mp=list(effect_table=data.frame(design_df=8)))
for(mode in c('unweighted','survey')) {
 res$design_mode <- mode
 res$qinfo <- q
 txt <- methods_en(res)
 check(grepl(sprintf('requested 4 groups into %d occupied groups of unequal size',q$k),txt,fixed=TRUE),
       paste(mode,'merged Methods states requested and actual counts and unequal sizes'))
 check(!grepl('each category represents approximately',txt,fixed=TRUE) && !grepl('Inf%',txt,fixed=TRUE),
       paste(mode,'merged Methods makes no equal-share claim'))
 check(grepl('P for trend',txt,fixed=TRUE),paste(mode,'retained grouping still describes trend'))
 res$qinfo <- q1
 txt <- methods_en(res)
 check(grepl(q1$skip_reason,txt,fixed=TRUE) && grepl('requested 4 groups',txt,fixed=TRUE) &&
       length(strsplit(q1$skip_reason,'[.!?]')[[1]])==1L,
       paste(mode,'skip Methods states the reason in one sentence'))
 check(!grepl('cut.point|P.for.trend|test for trend|across exposure|quantile and trend models|Inf%',txt,ignore.case=TRUE),
       paste(mode,'skip Methods omits auxiliary models, boundaries, trend and Inf%'))
}
for(qi in list(q,q1,qb)) {
 aw15 <- subset(run_qc(list(qinfo=qi)),id=='AW-15')
 note <- if(qi$skipped)qi$skip_reason else qi$grouping_note
 check(nrow(aw15)==1L && aw15$triggered && !aw15$blocking && grepl(note,aw15$message,fixed=TRUE),
       paste(if(qi$skipped)'skipped' else 'merged','AW-15 triggers with the precise nonblocking decision'))
}
check(!subset(run_qc(list(qinfo=qn)),id=='AW-15')$triggered,'ordinary quartiles do not trigger AW-15')
# Real native CLI: two inputs, including an auxiliary skip. No forced QC bypass.
out <- Sys.getenv('MEDSTAT_QUANTILE_TEST_OUTPUT',tempfile('quantile-ties-'))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
runner <- file.path(root,'skills/assoc-workflow/scripts/run_assoc.R')
rscript <- Sys.getenv('MEDSTAT_TEST_RSCRIPT',file.path(R.home('bin'),'Rscript'))
for(name in c('merged','skip')) {
 dat <- if(name=='merged')d else d1
 csv <- file.path(out,paste0(name,'.csv'));write.csv(dat,csv,row.names=FALSE)
 dat <- read.csv(csv) # Reference uses exactly the bytes read by the native CLI.
 runout <- file.path(out,name)
 args <- c(shQuote(runner),'--data',shQuote(csv),'--exposure','x','--exposure-type','continuous',
 '--outcome','y','--model','logistic','--model2','age','--model3','age,sex',
 '--model2-rationale','demographics','--model3-rationale','demographics',
 '--outdir',shQuote(runout),'--prefix','ties')
 log <- system2(rscript,args,stdout=TRUE,stderr=TRUE)
 writeLines(log,file.path(out,paste0(name,'.log')))
 check(is.null(attr(log,'status'))||attr(log,'status')==0L,paste(name,'real CLI exits zero'))
 et <- read.csv(file.path(runout,'tables/ties_model_progression.csv'))
 main <- et[et$term=='x' & (is.na(et$level)|et$level==''),]
 check(nrow(main)==3L,paste(name,'all three continuous main models retained'))
 for(i in 1:3) {
  f <- list(y~x,y~x+age,y~x+age+sex)[[i]]
  fit <- glm(f,data=dat,family=binomial())
  row <- main[main$analysis_id==paste0('model',i),]
  # Canonical CSV serialization is 15-digit; direct fitted estimate must match
  # its serialized decimal exactly, rather than use a statistical tolerance.
  want <- exp(coef(fit)[['x']]);buf <- tempfile();write.csv(data.frame(estimate=want),buf,row.names=FALSE)
  want_csv <- read.csv(buf)$estimate;unlink(buf)
  check(identical(row$estimate,want_csv),paste(name,'main estimate exact to canonical serialization, model',i))
 }
 qc <- read.csv(file.path(runout,'qc/ties_quantile_grouping.csv'))
 check(nrow(qc)==1L && nzchar(qc$note),paste(name,'QC records precise auxiliary decision'))
 rules <- read.csv(file.path(runout,'qc/ties_qc.csv'))
 aw15 <- rules[rules$id=='AW-15',]
 check(nrow(aw15)==1L && aw15$triggered && !aw15$blocking &&
       grepl(qc$note,aw15$message,fixed=TRUE),paste(name,'CLI AW-15 records the actual auxiliary decision'))
 draft <- paste(readLines(file.path(runout,'draft/ties_draft.md'),warn=FALSE),collapse='\n')
 methods <- strsplit(strsplit(draft,'## Methods',fixed=TRUE)[[1]][2],'## Results',fixed=TRUE)[[1]][1]
 if(name=='merged') check(grepl(q$grouping_note,methods,fixed=TRUE), 'merged CLI Methods states unequal grouping')
 else check(grepl(q1$skip_reason,methods,fixed=TRUE) &&
            !grepl('cut.point|P.for.trend|test for trend|across exposure|Inf%',methods,ignore.case=TRUE),
            'skip CLI Methods states reason without auxiliary claims')
 qd <- read.csv(file.path(runout,'tables/ties_quantile_detail.csv'))
 if(name=='merged')check(nrow(qd)==q$k && all(qd$n_unweighted>0), 'merged CLI emits k nonempty auxiliary rows')
 else check('note'%in%names(qd) && grepl('fewer than two',qd$note,fixed=TRUE),'skip CLI emits explicit note without auxiliary fit')
}
cat('ALL QUANTILE TIE TESTS PASSED\n')
