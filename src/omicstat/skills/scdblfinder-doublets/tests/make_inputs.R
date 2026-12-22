a<-commandArgs(TRUE);out<-a[1];dir.create(out,recursive=TRUE,showWarnings=FALSE);set.seed(20261207)
# Two cell populations plus heterotypic doublets built from one cell of each.
g<-300L;n1<-250L;n2<-250L;nd<-40L
mu1<-stats::rexp(g,1/3);mu2<-stats::rexp(g,1/3)
x<-cbind(matrix(stats::rpois(g*n1,mu1),g),matrix(stats::rpois(g*n2,mu2),g),matrix(stats::rpois(g*nd,mu1+mu2),g))
x[1,]<-x[1,]+1L
dimnames(x)<-list(sprintf("gene%04d",seq_len(g)),sprintf("cell%04d",seq_len(ncol(x))))
saveRDS(x,file.path(out,"counts.rds"))
utils::write.csv(data.frame(feature_id=rownames(x),x,check.names=FALSE),file.path(out,"counts.csv"),row.names=FALSE)
z<-x;z[1,2]<-0.5;saveRDS(z,file.path(out,"fractional.rds"))
z<-x;z[,3]<-0L;saveRDS(z,file.path(out,"zero-cell.rds"))
