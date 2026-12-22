a<-commandArgs(TRUE);out<-a[1];dir.create(out,recursive=TRUE,showWarnings=FALSE);set.seed(20261207)
`%||%`<-function(a,b)if(is.null(a))b else a
# Three cell types, each 90% own profile and 10% shared ambient profile.
g<-300L;k<-3L;n<-120L;type<-rep(seq_len(k),each=n)
profile<-matrix(stats::rexp(g*k,1/3),g,k);amb<-stats::rexp(g,1/3)
mu<-sapply(type,function(t)0.9*profile[,t]+0.1*amb)
x<-matrix(stats::rpois(length(mu),2*mu),g)
dimnames(x)<-list(sprintf("gene%04d",seq_len(g)),sprintf("cell%04d",seq_len(ncol(x))))
provenance<-function(path,json,sha=NULL,id="decontx_raw_counts"){
 jsonlite::write_json(list(refdata_id=id,source_url="https://example.org/synthetic-counts",version="1",licence="CC0-1.0",sha256=sha%||%digest::digest(file=path,algo="sha256"),permitted_use="software test"),json,auto_unbox=TRUE)
}
counts<-file.path(out,"counts.rds");saveRDS(x,counts)
provenance(counts,paste0(counts,".json"))
provenance(counts,file.path(out,"bad-sha.json"),sha=strrep("0",64))
writeLines("this is not json",file.path(out,"not-json.json"))
utils::write.csv(data.frame(barcode=colnames(x),cluster=paste0("type",type)),file.path(out,"clusters.csv"),row.names=FALSE)
z<-x;z[1,2]<-0.5;frac<-file.path(out,"fractional.rds");saveRDS(z,frac);provenance(frac,paste0(frac,".json"))
