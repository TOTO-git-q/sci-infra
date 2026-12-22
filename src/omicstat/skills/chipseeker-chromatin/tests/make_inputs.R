a<-commandArgs(TRUE);out<-a[1];dir.create(out,recursive=TRUE,showWarnings=FALSE);set.seed(20261207)
# 300 peaks on chr1 and 100 on chr2 of hg38, width 400, non-overlapping within a chromosome.
bed<-function(chrom,n,hi){s<-sort(sample.int(hi%/%1000L,n))*1000L;data.frame(chrom=chrom,start=s,end=s+400L,name=sprintf("%s_peak%03d",chrom,seq_len(n)))}
peaks<-rbind(bed("chr1",300L,240000000L),bed("chr2",100L,240000000L))
w<-function(d,f)utils::write.table(d,file.path(out,f),sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
w(peaks,"peaks_hg38.bed")
ens<-peaks;ens$chrom<-sub("^chr","",ens$chrom);w(ens,"ensembl-style.bed")
bad<-peaks;bad$end[1]<-bad$start[1];w(bad,"bad-coords.bed")
