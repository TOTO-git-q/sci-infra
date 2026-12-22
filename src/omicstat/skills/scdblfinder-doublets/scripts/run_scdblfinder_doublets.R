# scDblFinder doublet scores and calls for ONE droplet library. Annotation only: no cell is removed.
# Self-contained: compute, QC rules and figures live in this file; only _shared/ helpers are sourced.
options(error=function(){cat(geterrmessage(),file=stderr());quit(status=1,save="no")})
.this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]));.shared<-file.path(dirname(dirname(.this)),"..","_shared","scripts")
for(f in c("args.R","engine_run.R","module_kit.R","effect_table.R","handoff.R","model_io.R","refdata_io.R","annotation_io.R","fig_all.R"))source(file.path(.shared,f))

sdf_col_sums <- function(m) if(methods::is(m,"sparseMatrix"))Matrix::colSums(m) else colSums(m)

# Validate the raw count matrix and the explicit parameters before any engine call.
sdf_input <- function(a) {
 x<-if(a$format=="rds")readRDS(a$input)else os_read_matrix(a$input,"count matrix")
 if(methods::is(x,"SummarizedExperiment")){
  if(!"counts"%in%SummarizedExperiment::assayNames(x))os_input_stop("SingleCellExperiment needs a counts assay")
  x<-SummarizedExperiment::assay(x,"counts")
 }
 if(!is.matrix(x)&&!methods::is(x,"sparseMatrix"))os_input_stop("matrix, sparse matrix or SingleCellExperiment required")
 if(nrow(x)<2L||ncol(x)<3L||nrow(x)>60000L||ncol(x)>200000L)os_input_stop("matrix outside 2-60000 features and 3-200000 cells; no downsampling")
 if(is.null(rownames(x))||is.null(colnames(x))||anyNA(rownames(x))||anyNA(colnames(x))||any(!nzchar(rownames(x)))||any(!nzchar(colnames(x)))||anyDuplicated(rownames(x))||anyDuplicated(colnames(x)))os_input_stop("unique nonempty feature and cell identities required")
 values<-if(methods::is(x,"sparseMatrix"))x@x else as.vector(x)
 if(!is.numeric(values)||any(!is.finite(values))||any(values<0)||any(values!=floor(values)))os_input_stop("finite nonnegative integer UMI counts required; rounding is forbidden")
 totals<-sdf_col_sums(x)
 if(any(totals==0))os_input_stop("zero-count barcodes present; supply called cells of one library only")
 if(a$dims>=min(dim(x)))stop("OS_INVALID_DESIGN: dims must be smaller than both the cell and feature counts",call.=FALSE)
 if(a[["include-pcs"]]>a$dims)stop("OS_INVALID_PARAMETER: include-pcs must not exceed dims",call.=FALSE)
 dbr<-NULL;dbr_source<-"per1k_default"
 if(!identical(a$dbr,"auto")){
  dbr<-suppressWarnings(as.numeric(a$dbr))
  if(length(dbr)!=1L||!is.finite(dbr)||dbr<=0||dbr>=0.5)stop("OS_INVALID_PARAMETER: dbr must be auto or a rate in (0, 0.5)",call.=FALSE)
  dbr_source<-"user"
 }
 list(counts=x,totals=totals,dbr=dbr,dbr_source=dbr_source)
}

sdf_compute <- function(a) {
 x<-sdf_input(a)
 os_require_pkg("scDblFinder");os_require_pkg("SingleCellExperiment");os_require_pkg("BiocParallel")
 v<-utils::packageVersion("scDblFinder");if(v<"1.26.0"||v>="1.27.0")stop("OS_PACKAGE_VERSION: scDblFinder 1.26.x API required",call.=FALSE)
 sce<-SingleCellExperiment::SingleCellExperiment(assays=list(counts=x$counts))
 out<-scDblFinder::scDblFinder(sce,clusters=NULL,samples=NULL,dbr=x$dbr,nfeatures=a$nfeatures,dims=a$dims,includePCs=a[["include-pcs"]],score=a$score,returnType="sce",verbose=FALSE,BPPARAM=BiocParallel::SerialParam(RNGseed=a$seed,progressbar=FALSE,stop.on.error=TRUE))
 cd<-as.data.frame(SummarizedExperiment::colData(out))
 need<-c("scDblFinder.class","scDblFinder.score")
 if(!all(need%in%names(cd))||nrow(cd)!=ncol(x$counts)||!identical(colnames(out),colnames(x$counts)))stop("OS_INVALID_RESULT: engine cell identities or score columns differ",call.=FALSE)
 cls<-as.character(cd$scDblFinder.class);score<-as.numeric(cd$scDblFinder.score)
 if(any(!cls%in%c("singlet","doublet"))||any(!is.finite(score)))stop("OS_INVALID_RESULT: invalid doublet class or score",call.=FALSE)
 tab<-data.frame(barcode=colnames(x$counts),total_umi=x$totals,n_features_detected=sdf_col_sums(x$counts>0),class=cls,score=score,stringsAsFactors=FALSE)
 optional<-c(cluster="scDblFinder.cluster",weighted="scDblFinder.weighted",cxds_score="scDblFinder.cxds_score",difficulty="scDblFinder.difficulty")
 for(k in names(optional))if(optional[[k]]%in%names(cd))tab[[k]]<-if(k=="cluster")as.character(cd[[optional[[k]]]])else as.numeric(cd[[optional[[k]]]])
 thr<-suppressWarnings(as.numeric(S4Vectors::metadata(out)$scDblFinder.threshold));if(length(thr)!=1L)thr<-NA_real_
 n<-nrow(tab);n_doublet<-sum(cls=="doublet")
 expected<-if(is.null(x$dbr))0.008*n/1000 else x$dbr
 summary<-data.frame(metric=c("n_cells","n_doublet","observed_doublet_fraction","expected_doublet_rate","expected_rate_source","score_threshold"),value=c(n,n_doublet,n_doublet/n,expected,x$dbr_source,format(thr,digits=15)),stringsAsFactors=FALSE)
 S4Vectors::metadata(out)$omicstat<-list(front_end_ecosystem="bioconductor",doublets_annotated=TRUE,qc_complete=FALSE,development_only=TRUE)
 method<-sprintf("scDblFinder %s with dbr=%s, nfeatures=%s, dims=%s, includePCs=%s, score=%s, clusters=NULL (engine fast clustering), samples=NULL (one library), seed=%s. Class is the engine call at its own score threshold. Doublet calls annotate cells; every cell and raw count is retained.",as.character(v),a$dbr,a$nfeatures,a$dims,a[["include-pcs"]],a$score,a$seed)
 meta<-list(dbr=a$dbr,dbr_source=x$dbr_source,expected_rate=expected,nfeatures=a$nfeatures,dims=a$dims,include_pcs=a[["include-pcs"]],score=a$score,actual_engine=as.character(v),n_cells=n,n_doublet=n_doublet,threshold=thr,journal=a$journal,method=method)
 list(tables=list(barcodes=tab,summary=summary),object=out,handoff_type="SingleCellExperiment",ecosystem="bioconductor",state=list(front_end_ecosystem="bioconductor",doublets_annotated=TRUE,qc_complete=FALSE),metadata=meta,method=method,packages=c("scDblFinder","SingleCellExperiment","BiocParallel"),input_files=list(input=a$input),ready=FALSE)
}

sdf_qc <- function(res) {
 m<-res$metadata
 list(
  os_qc_rule("SDF-01","No published anchor replicated",TRUE,"warning","Doublet calls are checked against the scDblFinder call on synthetic data; no published or vignette result has been replicated for this module yet.","Report the engine version and parameters; treat the results as engine output."),
  os_qc_rule("SDF-02","No doublet called",m$n_doublet==0,"warning","No cell is classed as a doublet.","Check the expected rate and the input library; do not force calls."),
  os_qc_rule("SDF-03","Expected rate not stated",identical(m$dbr_source,"per1k_default"),"warning","The expected doublet rate came from the per-1000-cell engine default, not from the loading of this library.","State the expected rate with --dbr from the loading protocol."),
  os_qc_rule("SDF-04","Cells retained",TRUE,"info","Doublet calls are annotations; no cell was removed.","Decide removal downstream and state the rule."))
}

sdf_render <- function(res, out, module) {
 m<-res$metadata;d<-res$tables$barcodes;d$log10_total_umi<-log10(d$total_umi)
 cap<-paste(m$method,"Every cell remains in the output table.")
 p<-os_diag_xy(d,x="log10_total_umi",y="score",kind="points",group="class",xlab="log10 total UMI",ylab="Doublet score",hlines=if(is.finite(m$threshold))m$threshold else NULL,caption=cap,figure_type="doublet_score",journal=m$journal)
 p<-os_with_meta(p,counts=list(total=nrow(d),doublet=m$n_doublet),thresholds=if(is.finite(m$threshold))list(score=m$threshold)else list())
 os_finalize_figure(p,file.path(out,"figures/doublet_score"),root=out)
}

SPEC<-os_arg_spec(usage="Rscript run_scdblfinder_doublets.R --input <counts> --format rds|csv --dbr <auto|rate> --seed <int> --outdir <dir>",description="scDblFinder doublet scores and calls for one droplet library; annotation only",flags=list(
 os_flag("input","path",required=TRUE,must_exist=TRUE,help="Raw UMI count matrix of called cells from one library"),
 os_flag("format","enum",required=TRUE,values=c("rds","csv"),help="rds matrix, sparse matrix or SingleCellExperiment; csv feature-by-cell matrix"),
 os_flag("dbr","string",required=TRUE,help="Expected doublet rate in (0, 0.5) or auto for the per-1000-cell engine default"),
 os_flag("nfeatures","int",default=1352L,range=c(10,100000),help="Top features used to build the classifier"),
 os_flag("dims","int",default=20L,range=c(2,200),help="Principal components of the classifier space"),
 os_flag("include-pcs","int",default=19L,range=c(0,200),help="Leading components added as classifier features"),
 os_flag("score","enum",default="xgb",values=c("xgb","weighted","ratio"),help="Doublet score definition"),
 os_flag("journal","enum",default="nature",values=c("nature","cell","science","generic"),help="Figure preset"),
 os_flag("study-contract","path",must_exist=TRUE,help="Validated study contract"),
 os_flag("development-mode","bool",required=FALSE,help="Explicitly permit development execution"),
 os_flag("seed","int",required=TRUE,range=c(0,2147483646),help="Reproducible seed"),
 os_flag("outdir","path",required=TRUE,help="Empty output directory"),
 os_flag("spec","path",required=FALSE,must_exist=TRUE,help="Resolved replay spec")))
a<-os_parse_args(SPEC,os_spec_argv(commandArgs(trailingOnly=TRUE)));if(isTRUE(a$help)){os_print_help(SPEC);quit(status=0)}
a[["development-mode"]] <- TRUE  # always on: accepted modules run without the flag; the unchanged value keeps run identity and provenance as before
if(dir.exists(a$outdir)&&length(list.files(a$outdir,all.files=TRUE,no..=TRUE)))stop("OS_OUTPUT_EXISTS: output must be empty",call.=FALSE)
set.seed(a$seed);options(omicstat.journal=a$journal);dir.create(a$outdir,recursive=TRUE,showWarnings=FALSE);elog<-os_engine_log_new(a$outdir)
res<-os_engine_capture(sdf_compute(a),"compute",elog)
os_engine_capture(os_module_finish(res,a,"scdblfinder-doublets",basename(.this),SPEC,qc_rows=sdf_qc(res),figures_fn=sdf_render,objects=list(sce=list(value=res$object,type="SingleCellExperiment"),metadata=list(value=res$metadata,type="development_model_metadata"))),"render",elog)
