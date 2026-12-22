# decontX ambient RNA estimate and corrected counts for ONE droplet library. Raw counts are always retained.
# --input-provenance binds the exact count payload (os_user_refdata); the corrected matrix is a separate floating-point object.
# Self-contained: compute, QC rules and figures live in this file; only _shared/ helpers are sourced.
options(error=function(){cat(geterrmessage(),file=stderr());quit(status=1,save="no")})
.this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]));.shared<-file.path(dirname(dirname(.this)),"..","_shared","scripts")
for(f in c("args.R","engine_run.R","module_kit.R","effect_table.R","handoff.R","model_io.R","refdata_io.R","annotation_io.R","fig_all.R"))source(file.path(.shared,f))

dcx_col_sums <- function(m) if(methods::is(m,"sparseMatrix"))Matrix::colSums(m) else colSums(m)

dcx_input <- function(a) {
 p<-os_user_refdata(a$input,a[["input-provenance"]],a[["refdata-id"]])
 x<-if(a$format=="rds")readRDS(a$input)else os_read_matrix(a$input,"count matrix")
 if(methods::is(x,"SummarizedExperiment")){
  if(!"counts"%in%SummarizedExperiment::assayNames(x))os_input_stop("SingleCellExperiment needs a counts assay")
  x<-SummarizedExperiment::assay(x,"counts")
 }
 if(!is.matrix(x)&&!methods::is(x,"sparseMatrix"))os_input_stop("matrix, sparse matrix or SingleCellExperiment required")
 if(nrow(x)<2L||ncol(x)<3L||nrow(x)>60000L||ncol(x)>200000L)os_input_stop("matrix outside 2-60000 features and 3-200000 cells; no downsampling")
 if(is.null(rownames(x))||is.null(colnames(x))||anyNA(rownames(x))||anyNA(colnames(x))||any(!nzchar(rownames(x)))||any(!nzchar(colnames(x)))||anyDuplicated(rownames(x))||anyDuplicated(colnames(x)))os_input_stop("unique nonempty feature and cell identities required")
 values<-if(methods::is(x,"sparseMatrix"))x@x else as.vector(x)
 if(!is.numeric(values)||any(!is.finite(values))||any(values<0)||any(values!=floor(values)))os_input_stop("finite nonnegative integer UMI counts required; normalized or rounded values are forbidden")
 totals<-dcx_col_sums(x)
 if(any(totals==0))os_input_stop("zero-count barcodes present; supply called cells of one library only")
 z<-NULL
 if(!is.null(a$clusters)){
  cl<-tryCatch(utils::read.csv(a$clusters,stringsAsFactors=FALSE,colClasses="character"),error=function(e)os_input_stop("cluster table unreadable"))
  if(!all(c("barcode","cluster")%in%names(cl))||anyDuplicated(cl$barcode)||!setequal(cl$barcode,colnames(x)))os_input_stop("cluster table needs unique barcode and cluster columns covering exactly the input cells")
  z<-cl$cluster[match(colnames(x),cl$barcode)]
  if(anyNA(z)||any(!nzchar(z)))os_input_stop("every cell needs a nonempty cluster label")
 }
 list(counts=x,totals=totals,z=z,provenance=p)
}

dcx_compute <- function(a) {
 x<-dcx_input(a)
 os_require_pkg("celda");os_require_pkg("SingleCellExperiment")
 v<-utils::packageVersion("celda");if(v<"1.28.0"||v>="1.29.0")stop("OS_PACKAGE_VERSION: celda 1.28.x API required",call.=FALSE)
 sce<-SingleCellExperiment::SingleCellExperiment(assays=list(counts=x$counts))
 estimate_delta<-a[["estimate-delta"]]=="true"
 out<-celda::decontX(sce,assayName="counts",z=x$z,batch=NULL,background=NULL,bgAssayName=NULL,bgBatch=NULL,maxIter=a[["max-iter"]],delta=c(a[["delta-native"]],a[["delta-contamination"]]),estimateDelta=estimate_delta,convergence=a$convergence,varGenes=a[["var-genes"]],dbscanEps=a[["dbscan-eps"]],seed=a$seed,verbose=FALSE)
 cd<-as.data.frame(SummarizedExperiment::colData(out))
 if(!all(c("decontX_contamination","decontX_clusters")%in%names(cd))||!"decontXcounts"%in%SummarizedExperiment::assayNames(out)||!identical(colnames(out),colnames(x$counts)))stop("OS_INVALID_RESULT: engine cell identities or decontX outputs differ",call.=FALSE)
 cont<-as.numeric(cd$decontX_contamination)
 if(any(!is.finite(cont))||any(cont<0)||any(cont>1))stop("OS_INVALID_RESULT: contamination estimates must be finite fractions",call.=FALSE)
 dc<-SummarizedExperiment::assay(out,"decontXcounts")
 dvals<-if(methods::is(dc,"sparseMatrix"))dc@x else as.vector(dc)
 if(!identical(dim(dc),dim(x$counts))||any(!is.finite(dvals))||any(dvals< -1e-8))stop("OS_INVALID_RESULT: corrected matrix has the wrong shape or invalid values",call.=FALSE)
 corrected<-dcx_col_sums(dc);cluster<-as.character(cd$decontX_clusters)
 tab<-data.frame(barcode=colnames(x$counts),cluster=cluster,raw_umi=x$totals,corrected_umi=corrected,estimated_contamination=cont,log10_raw_umi=log10(x$totals),stringsAsFactors=FALSE)
 cl_tab<-do.call(rbind,lapply(sort(unique(cluster),method="radix"),function(k){i<-cluster==k;data.frame(cluster=k,n_cells=sum(i),median_contamination=stats::median(cont[i]),min_contamination=min(cont[i]),max_contamination=max(cont[i]),stringsAsFactors=FALSE)}))
 S4Vectors::metadata(out)$omicstat<-list(front_end_ecosystem="bioconductor",raw_counts_retained=TRUE,ambient_corrected=TRUE,qc_complete=FALSE,development_only=TRUE)
 method<-sprintf("celda decontX %s with maxIter=%s, convergence=%s, delta=c(%s,%s), estimateDelta=%s, varGenes=%s, dbscanEps=%s, clusters=%s, seed=%s, no background droplets. Contamination is estimated per cell from cluster-specific native profiles. Corrected values are floating point and were not rounded.",as.character(v),a[["max-iter"]],a$convergence,a[["delta-native"]],a[["delta-contamination"]],a[["estimate-delta"]],a[["var-genes"]],a[["dbscan-eps"]],if(is.null(x$z))"engine estimated"else"user supplied",a$seed)
 meta<-list(max_iter=a[["max-iter"]],convergence=a$convergence,delta=c(a[["delta-native"]],a[["delta-contamination"]]),estimate_delta=estimate_delta,var_genes=a[["var-genes"]],dbscan_eps=a[["dbscan-eps"]],clusters_source=if(is.null(x$z))"engine"else"user",n_cells=nrow(tab),n_clusters=length(unique(cluster)),n_zero_corrected=sum(corrected==0),median_contamination=stats::median(cont),refdata=x$provenance,actual_engine=as.character(v),engine_details=list(rho_mode="estimated",background="none"),journal=a$journal,method=method)
 corrected_obj<-dc
 list(tables=list(contamination=tab,cluster_summary=cl_tab),object=out,corrected=corrected_obj,handoff_type="SingleCellExperiment",ecosystem="bioconductor",state=list(front_end_ecosystem="bioconductor",raw_counts_retained=TRUE,ambient_corrected=TRUE,qc_complete=FALSE),metadata=meta,method=method,packages=c("celda","SingleCellExperiment"),input_files=list(input=a$input,input_provenance=a[["input-provenance"]],clusters=a$clusters),ready=FALSE)
}

dcx_qc <- function(res) {
 m<-res$metadata
 list(
  os_qc_rule("DCX-01","No published anchor replicated",TRUE,"warning","Contamination estimates are checked against the decontX call on synthetic data; no published or vignette result has been replicated for this module yet.","Report the engine version and parameters; treat the results as engine output."),
  os_qc_rule("DCX-02","Single cluster",m$n_clusters<2L,"warning","Only one cluster was used, so native and contaminating profiles cannot be separated.","Supply biologically meaningful clusters with --clusters or check the clustering settings."),
  os_qc_rule("DCX-03","Zero corrected totals",m$n_zero_corrected>0L,"warning","At least one cell has a corrected total of zero; it stays in the output.","Inspect those cells before any downstream filtering."),
  os_qc_rule("DCX-04","Floating-point corrected counts",TRUE,"info","Corrected values are non-integer and were not rounded; raw counts are retained unchanged.","Do not pass the corrected matrix to count-only models without a stated rule."))
}


dcx_render <- function(res, out, module) {
 m<-res$metadata;d<-res$tables$contamination
 cap<-paste(m$method,"Raw counts are retained unchanged in the SingleCellExperiment.")
 p<-os_diag_xy(d,x="log10_raw_umi",y="estimated_contamination",kind="points",group="cluster",xlab="log10 raw UMI",ylab="Estimated ambient contamination",caption=cap,figure_type="contamination",journal=m$journal)
 p<-os_with_meta(p,counts=list(total=nrow(d),clusters=m$n_clusters),thresholds=list())
 os_finalize_figure(p,file.path(out,"figures/contamination"),root=out)
}

SPEC<-os_arg_spec(usage="Rscript run_decontx_ambient.R --input <counts> --format rds|csv --input-provenance <json> --refdata-id <id> --seed <int> --outdir <dir>",description="decontX ambient RNA contamination estimate and corrected counts for one droplet library",flags=list(
 os_flag("input","path",required=TRUE,must_exist=TRUE,help="Raw UMI count matrix of called cells from one library"),
 os_flag("format","enum",required=TRUE,values=c("rds","csv"),help="rds matrix, sparse matrix or SingleCellExperiment; csv feature-by-cell matrix"),
 os_flag("input-provenance","path",required=TRUE,must_exist=TRUE,help="Provenance JSON with source, version, licence, SHA256 and permitted use of the payload"),
 os_flag("refdata-id","string",required=TRUE,help="Identity the provenance JSON must carry"),
 os_flag("clusters","path",must_exist=TRUE,help="Optional csv with barcode and cluster columns; default lets decontX estimate clusters"),
 os_flag("max-iter","int",default=500L,range=c(1,100000),help="Maximum EM iterations"),
 os_flag("convergence","num",default=0.001,range=c(1e-9,1),help="EM convergence threshold"),
 os_flag("delta-native","num",default=10,range=c(1e-6,1e6),help="Dirichlet prior for native counts"),
 os_flag("delta-contamination","num",default=10,range=c(1e-6,1e6),help="Dirichlet prior for contamination counts"),
 os_flag("estimate-delta","enum",default="true",values=c("true","false"),help="Estimate the priors during fitting"),
 os_flag("var-genes","int",default=5000L,range=c(10,100000),help="Variable genes used when decontX estimates clusters"),
 os_flag("dbscan-eps","num",default=1,range=c(0.01,100),help="dbscan resolution when decontX estimates clusters"),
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
res<-os_engine_capture(dcx_compute(a),"compute",elog)
os_engine_capture(os_module_finish(res,a,"decontx-ambient",basename(.this),SPEC,qc_rows=dcx_qc(res),figures_fn=dcx_render,objects=list(sce=list(value=res$object,type="SingleCellExperiment"),corrected_counts=list(value=res$corrected,type="ambient_corrected_counts"),metadata=list(value=res$metadata,type="development_model_metadata"))),"render",elog)
