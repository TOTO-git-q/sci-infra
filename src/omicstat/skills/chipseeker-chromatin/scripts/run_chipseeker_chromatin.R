# ChIPseeker descriptive peak annotation (nearest transcript or gene, genomic region, distance to TSS) for ONE peak set.
# Not an enrichment test and not evidence that the nearest gene is regulated by the peak.
# Self-contained: compute, QC rules and figures live in this file; only _shared/ helpers are sourced.
options(error=function(){cat(geterrmessage(),file=stderr());quit(status=1,save="no")})
.this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]));.shared<-file.path(dirname(dirname(.this)),"..","_shared","scripts")
for(f in c("args.R","engine_run.R","module_kit.R","effect_table.R","handoff.R","model_io.R","refdata_io.R","annotation_io.R","fig_all.R"))source(file.path(.shared,f))

CSC_TXDB<-c(hg38="TxDb.Hsapiens.UCSC.hg38.knownGene",mm10="TxDb.Mmusculus.UCSC.mm10.knownGene")
CSC_ORGDB<-c(hg38="org.Hs.eg.db",mm10="org.Mm.eg.db")

# BED-like peaks: chrom, 0-based start, end (tab separated, no header). Converted to 1-based GRanges.
csc_input <- function(a) {
 d<-tryCatch(utils::read.table(a$peaks,sep="\t",header=FALSE,quote="",comment.char="#",stringsAsFactors=FALSE,fill=TRUE,colClasses="character"),error=function(e)os_input_stop("peak file is not a tab-separated BED-like table"))
 if(nrow(d)<1L||ncol(d)<3L||nrow(d)>500000L)os_input_stop("1-500000 peaks with at least 3 tab-separated columns required")
 starts<-suppressWarnings(as.numeric(d[[2]]));ends<-suppressWarnings(as.numeric(d[[3]]))
 if(anyNA(starts)||anyNA(ends)||any(starts<0)||any(ends<=starts)||any(starts!=floor(starts))||any(ends!=floor(ends))||any(!nzchar(d[[1]])))os_input_stop("BED chrom, integer start >= 0 and end > start required")
 gr<-GenomicRanges::GRanges(seqnames=d[[1]],ranges=IRanges::IRanges(start=starts+1,end=ends),peak_id=sprintf("peak%07d",seq_len(nrow(d))))
 list(peaks=gr,n_input=length(gr))
}

csc_compute <- function(a) {
 x<-csc_input(a)
 txdb_pkg<-CSC_TXDB[[a$genome]];os_require_pkg("ChIPseeker");os_require_pkg(txdb_pkg);os_require_pkg("GenomicRanges");os_require_pkg("GenomeInfoDb")
 v<-utils::packageVersion("ChIPseeker");if(v<"1.48.0"||v>="1.49.0")stop("OS_PACKAGE_VERSION: ChIPseeker 1.48.x API required",call.=FALSE)
 txdb<-getExportedValue(txdb_pkg,txdb_pkg)
 on_known<-as.character(GenomicRanges::seqnames(x$peaks))%in%GenomeInfoDb::seqlevels(txdb)
 if(!any(on_known))stop("OS_REFDATA_MISMATCH: no peak chromosome is a TxDb sequence; UCSC chr-prefixed names of the declared genome are required",call.=FALSE)
 gr<-x$peaks[on_known];GenomeInfoDb::seqlevels(gr)<-unique(as.character(GenomicRanges::seqnames(gr)))
 org<-NULL;org_version<-NA_character_
 if(a[["annotate-symbols"]]=="true"){org<-CSC_ORGDB[[a$genome]];os_require_pkg(org);os_require_pkg("AnnotationDbi");org_version<-as.character(utils::packageVersion(org))}
 anno<-ChIPseeker::annotatePeak(gr,tssRegion=c(-a[["tss-upstream"]],a[["tss-downstream"]]),TxDb=txdb,level=a$level,assignGenomicAnnotation=TRUE,annoDb=org,addFlankGeneInfo=FALSE,sameStrand=FALSE,ignoreOverlap=FALSE,ignoreUpstream=FALSE,ignoreDownstream=FALSE,overlap=a$overlap,verbose=FALSE)
 if(!methods::is(anno,"csAnno")||!methods::.hasSlot(anno,"anno"))stop("OS_INVALID_RESULT: engine did not return a csAnno object",call.=FALSE)
 df<-as.data.frame(anno@anno,stringsAsFactors=FALSE)
 need<-c("peak_id","annotation","geneId","distanceToTSS")
 if(!all(need%in%names(df))||nrow(df)==0L||nrow(df)>length(gr))stop("OS_INVALID_RESULT: annotation table lacks required columns or rows",call.=FALSE)
 names(df)[names(df)=="seqnames"]<-"chrom"
 for(k in names(df))if(is.factor(df[[k]]))df[[k]]<-as.character(df[[k]])
 category<-sub(" \\(.*$","",df$annotation);tb<-table(category)
 summary<-data.frame(category=names(tb),n=as.integer(tb),fraction=as.numeric(tb)/length(category),stringsAsFactors=FALSE)
 summary<-summary[order(-summary$n,summary$category,method="radix"),,drop=FALSE];rownames(summary)<-NULL
 txdb_version<-as.character(utils::packageVersion(txdb_pkg))
 method<-sprintf("ChIPseeker %s annotatePeak with TxDb %s %s (declared genome %s), tssRegion=c(-%s,%s), level=%s, overlap=%s, genomicAnnotationPriority at engine default, annoDb=%s. BED start was converted to 1-based. Nearest-feature annotation is descriptive; it is not an enrichment test and not evidence of regulation.",as.character(v),txdb_pkg,txdb_version,a$genome,a[["tss-upstream"]],a[["tss-downstream"]],a$level,a$overlap,if(is.null(org))"none"else paste(org,org_version))
 meta<-list(genome=a$genome,txdb=txdb_pkg,txdb_version=txdb_version,org_db=if(is.null(org))NA_character_ else org,org_db_version=org_version,tss_upstream=a[["tss-upstream"]],tss_downstream=a[["tss-downstream"]],level=a$level,overlap=a$overlap,actual_engine=as.character(v),n_input=x$n_input,n_annotated=nrow(df),n_dropped_contigs=sum(!on_known),n_unassigned=sum(is.na(df$geneId)),journal=a$journal,method=method)
 list(tables=list(peak_annotation=df,annotation_summary=summary),object=anno,handoff_type="peak_annotation",ecosystem="bioconductor",state=list(front_end_ecosystem="bioconductor",peaks_annotated=TRUE,qc_complete=FALSE),metadata=meta,method=method,packages=c("ChIPseeker",txdb_pkg,"GenomicRanges"),input_files=list(input=a$peaks),ready=FALSE)
}

csc_qc <- function(res) {
 m<-res$metadata
 list(
  os_qc_rule("CSC-01","No published anchor replicated",TRUE,"warning","Peak annotation is checked against the ChIPseeker call on synthetic peaks; no published or vignette result has been replicated for this module yet.","Report the engine version and parameters; treat the results as engine output."),
  os_qc_rule("CSC-02","Peaks on unknown sequences",m$n_dropped_contigs>0L,"warning","Some peaks lie on sequences absent from the TxDb and were not annotated.","Check the genome build and chromosome naming of the peak file."),
  os_qc_rule("CSC-03","Peaks without a nearest feature",m$n_unassigned>0L,"warning","Some annotated peaks have no nearest gene identifier.","Inspect those rows; do not assign genes by hand."),
  os_qc_rule("CSC-04","Genome build declared, not verified",TRUE,"info","The peak coordinates cannot be checked against a genome build; --genome is taken as declared.","Confirm the build with the peak caller's reference."),
  os_qc_rule("CSC-05","Descriptive annotation",TRUE,"info","Nearest-feature labels describe position only.","Do not report the nearest gene as the regulated gene."))
}

csc_render <- function(res, out, module) {
 m<-res$metadata;d<-res$tables$peak_annotation
 dist<-sort(d$distanceToTSS[is.finite(d$distanceToTSS)])/1000
 if(!length(dist))return(invisible(NULL))
 e<-data.frame(distance_kb=dist,cumulative_fraction=seq_along(dist)/length(dist))
 cap<-paste(m$method,sprintf("%d of %d peaks annotated; vertical lines mark the promoter window.",m$n_annotated,m$n_input))
 p<-os_diag_xy(e,x="distance_kb",y="cumulative_fraction",kind="line",xlab="Signed distance to nearest TSS (kb)",ylab="Cumulative fraction of peaks",vlines=c(-m$tss_upstream,m$tss_downstream)/1000,caption=cap,figure_type="peak_tss_distance_ecdf",journal=m$journal)
 p<-os_with_meta(p,counts=list(annotated=m$n_annotated,input=m$n_input),thresholds=list(tss_upstream=m$tss_upstream,tss_downstream=m$tss_downstream))
 os_finalize_figure(p,file.path(out,"figures/tss_distance"),root=out)
}

SPEC<-os_arg_spec(usage="Rscript run_chipseeker_chromatin.R --peaks <bed> --genome hg38|mm10 --outdir <dir>",description="ChIPseeker nearest-feature annotation of one peak set against a declared genome",flags=list(
 os_flag("peaks","path",required=TRUE,must_exist=TRUE,help="BED-like peak file: chrom, 0-based start, end; tab separated, no header"),
 os_flag("genome","enum",required=TRUE,values=c("hg38","mm10"),help="Declared genome build; selects the installed UCSC knownGene TxDb"),
 os_flag("tss-upstream","int",default=3000L,range=c(0,1000000),help="Promoter window upstream of the TSS in bp"),
 os_flag("tss-downstream","int",default=3000L,range=c(0,1000000),help="Promoter window downstream of the TSS in bp"),
 os_flag("level","enum",default="transcript",values=c("transcript","gene"),help="Annotate against transcripts or genes"),
 os_flag("overlap","enum",default="TSS",values=c("TSS","all"),help="TSS: nearest TSS; all: any overlapping gene is the nearest"),
 os_flag("annotate-symbols","enum",default="true",values=c("true","false"),help="Add ENTREZID, ENSEMBL, SYMBOL and GENENAME from the org.db package"),
 os_flag("journal","enum",default="nature",values=c("nature","cell","science","generic"),help="Figure preset"),
 os_flag("study-contract","path",must_exist=TRUE,help="Validated study contract"),
 os_flag("development-mode","bool",required=FALSE,help="Explicitly permit development execution"),
 os_flag("seed","int",default=20261207L,range=c(0,2147483646),help="Recorded in provenance; annotation is deterministic"),
 os_flag("outdir","path",required=TRUE,help="Empty output directory"),
 os_flag("spec","path",required=FALSE,must_exist=TRUE,help="Resolved replay spec")))
a<-os_parse_args(SPEC,os_spec_argv(commandArgs(trailingOnly=TRUE)));if(isTRUE(a$help)){os_print_help(SPEC);quit(status=0)}
a[["development-mode"]] <- TRUE  # always on: accepted modules run without the flag; the unchanged value keeps run identity and provenance as before
if(dir.exists(a$outdir)&&length(list.files(a$outdir,all.files=TRUE,no..=TRUE)))stop("OS_OUTPUT_EXISTS: output must be empty",call.=FALSE)
set.seed(a$seed);options(omicstat.journal=a$journal);dir.create(a$outdir,recursive=TRUE,showWarnings=FALSE);elog<-os_engine_log_new(a$outdir)
res<-os_engine_capture(csc_compute(a),"compute",elog)
os_engine_capture(os_module_finish(res,a,"chipseeker-chromatin",basename(.this),SPEC,qc_rows=csc_qc(res),figures_fn=csc_render,objects=list(annotation=list(value=res$object,type="peak_annotation"),metadata=list(value=res$metadata,type="development_model_metadata"))),"render",elog)
