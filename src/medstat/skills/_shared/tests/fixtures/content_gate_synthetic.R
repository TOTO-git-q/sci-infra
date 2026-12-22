# Publicly shareable synthetic fixtures; no patient or cross-repository data.
args <- commandArgs(TRUE); out <- args[1]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(103)
n <- 500L
age <- round(rnorm(n,55,10),2); marker <- round(rnorm(n,10,2),3)
sex <- factor(sample(c("Female","Male"),n,TRUE))
p <- plogis(-1+.35*(marker-10)+.02*(age-55)+.2*(sex=="Male"))
event <- rbinom(n,1,p)
d <- data.frame(age=age,marker=marker,sex=sex,event=event,positive=factor(ifelse(event==1,"Positive","Negative")))
write.csv(d,file.path(out,"clinical.csv"),row.names=FALSE)
x <- seq_len(120L)
dd <- data.frame(row_key=x,score=round(15+.05*x+rnorm(120,0,2),3),group=rep(c("Reference","Comparison"),each=60))
write.csv(dd,file.path(out,"distribution.csv"),row.names=FALSE)
