# spacexr RCTD cell-type deconvolution of spatial pixels against a single-cell reference (createRctd + runRctd, spacexr 1.4.x).
# Output weights are model proportions per pixel, not cell counts. Self-contained: compute, QC rules and figures live here.
options(error=function(){cat(geterrmessage(),file=stderr());quit(status=1,save="no")})
.this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]));.shared<-file.path(dirname(dirname(.this)),"..","_shared","scripts")
for(f in c("args.R","engine_run.R","module_kit.R","effect_table.R","handoff.R","model_io.R","refdata_io.R","annotation_io.R","fig_all.R"))source(file.path(.shared,f))

# The engine takes the counts assay, or the only assay; anything ambiguous is refused here.
spd_counts <- function(se, label) {
 nm<-SummarizedExperiment::assayNames(se)
 if("counts"%in%nm)return(SummarizedExperiment::assay(se,"counts"))
 if(length(nm)==1L||(length(SummarizedExperiment::assays(se))==1L))return(SummarizedExperiment::assay(se,1))
 os_input_stop(paste(label,"needs a counts assay or exactly one assay"))
}
spd_check_counts <- function(m, label) {
 values<-if(methods::is(m,"sparseMatrix"))m@x else as.vector(m)
 if(!is.numeric(values)||any(!is.finite(values))||any(values<0)||any(values!=floor(values)))os_input_stop(paste(label,"needs finite nonnegative integer UMI counts"))
 if(is.null(rownames(m))||is.null(colnames(m))||anyNA(rownames(m))||anyNA(colnames(m))||anyDuplicated(rownames(m))||anyDuplicated(colnames(m)))os_input_stop(paste(label,"needs unique feature and column identities"))
}

spd_input <- function(a) {
 sp<-readRDS(a$spatial);ref<-readRDS(a$reference)
 if(!methods::is(sp,"SpatialExperiment"))os_input_stop("spatial must be a SpatialExperiment")
 if(!methods::is(ref,"SummarizedExperiment"))os_input_stop("reference must be a SummarizedExperiment or SingleCellExperiment")
 sc<-spd_counts(sp,"spatial");rc<-spd_counts(ref,"reference");spd_check_counts(sc,"spatial");spd_check_counts(rc,"reference")
 if(ncol(sp)>100000L)os_input_stop("more than 100000 pixels; no downsampling")
 col<-a[["cell-type-col"]];cd<-SummarizedExperiment::colData(ref)
 if(!col%in%names(cd))os_input_stop(sprintf("reference colData has no column '%s'",col))
 labels<-as.character(cd[[col]])
 if(anyNA(labels)||any(!nzchar(labels)))os_input_stop("every reference cell needs a nonempty cell-type label")
 if(length(unique(labels))<2L)stop("OS_INVALID_DESIGN: at least two reference cell types required",call.=FALSE)
 if(length(intersect(rownames(sc),rownames(rc)))<2L)stop("OS_INVALID_DESIGN: spatial and reference share fewer than two genes",call.=FALSE)
 list(spatial=sp,reference=ref,ref_types=sort(unique(labels),method="radix"),n_ref_cells=length(labels),n_shared_genes=length(intersect(rownames(sc),rownames(rc))))
}

spd_compute <- function(a) {
 x<-spd_input(a)
 os_require_pkg("spacexr");os_require_pkg("SpatialExperiment");os_require_pkg("SummarizedExperiment")
 v<-utils::packageVersion("spacexr");if(v<"1.4.0"||v>="1.5.0")stop("OS_PACKAGE_VERSION: spacexr 1.4.x API required",call.=FALSE)
 rctd_data<-spacexr::createRctd(spatial_experiment=x$spatial,reference_experiment=x$reference,cell_type_col=a[["cell-type-col"]],require_int=TRUE,UMI_min=a[["umi-min"]],ref_n_cells_min=a[["ref-n-cells-min"]])
 res<-spacexr::runRctd(rctd_data,rctd_mode=a$mode,max_cores=a[["max-cores"]],max_multi_types=a[["max-multi-types"]],confidence_threshold=a[["confidence-threshold"]],doublet_threshold=a[["doublet-threshold"]])
 if(!methods::is(res,"SpatialExperiment")||!"weights"%in%SummarizedExperiment::assayNames(res)||!all(colnames(res)%in%colnames(x$spatial)))stop("OS_INVALID_RESULT: engine result is not a SpatialExperiment of the input pixels with a weights assay",call.=FALSE)
 w<-as.matrix(SummarizedExperiment::assay(res,"weights"))
 cs<-colSums(w)
 if(any(!is.finite(w))||any(w< -1e-8)||any(!(abs(cs-1)<1e-6|abs(cs)<1e-8)))stop("OS_INVALID_RESULT: weights must be finite proportions that sum to 1 per pixel (0 for rejected pixels)",call.=FALSE)
 wt<-t(w);rejected<-abs(cs)<1e-8
 dominant<-ifelse(rejected,"rejected",colnames(wt)[max.col(wt,ties.method="first")])
 cd<-as.data.frame(SummarizedExperiment::colData(res))
 pick<-function(k)if(k%in%names(cd))as.character(cd[[k]])else rep(NA_character_,ncol(res))
 xy<-SpatialExperiment::spatialCoords(res);coord_names<-colnames(xy);if(is.null(coord_names))coord_names<-c("x","y")
 wdf<-as.data.frame(wt,stringsAsFactors=FALSE);names(wdf)<-paste0("weight_",colnames(wt))
 tab<-data.frame(pixel=colnames(res),n_umi=if("nUMI"%in%names(cd))as.numeric(cd$nUMI)else NA_real_,spot_class=pick("spot_class"),first_type=pick("first_type"),second_type=pick("second_type"),dominant_type=dominant,x=as.numeric(xy[,1]),y=as.numeric(xy[,2]),wdf,check.names=FALSE,stringsAsFactors=FALSE)
 kept<-!rejected
 types<-colnames(wt)
 summary<-data.frame(cell_type=types,mean_weight=vapply(types,function(k)if(any(kept))mean(wt[kept,k])else NA_real_,numeric(1)),n_pixels_dominant=vapply(types,function(k)sum(dominant==k),numeric(1)),stringsAsFactors=FALSE)
 rownames(summary)<-NULL
 dropped<-setdiff(x$ref_types,types)
 method<-sprintf("spacexr %s RCTD: createRctd(cell_type_col=%s, UMI_min=%s, ref_n_cells_min=%s, require_int=TRUE) then runRctd(rctd_mode=%s, max_cores=%s, max_multi_types=%s, confidence_threshold=%s, doublet_threshold=%s). Weights are model proportions of cell types per pixel, not cell counts; pixels removed by the engine filters or rejected by RCTD are not given proportions.",as.character(v),a[["cell-type-col"]],a[["umi-min"]],a[["ref-n-cells-min"]],a$mode,a[["max-cores"]],a[["max-multi-types"]],a[["confidence-threshold"]],a[["doublet-threshold"]])
 meta<-list(mode=a$mode,cell_type_col=a[["cell-type-col"]],umi_min=a[["umi-min"]],ref_n_cells_min=a[["ref-n-cells-min"]],max_cores=a[["max-cores"]],max_multi_types=a[["max-multi-types"]],confidence_threshold=a[["confidence-threshold"]],doublet_threshold=a[["doublet-threshold"]],actual_engine=as.character(v),n_pixels_input=ncol(x$spatial),n_pixels_kept=ncol(res),n_rejected=sum(rejected),n_ref_cells=x$n_ref_cells,n_shared_genes=x$n_shared_genes,ref_types_dropped=dropped,coord_names=coord_names,journal=a$journal,method=method)
 S4Vectors::metadata(res)$omicstat<-list(front_end_ecosystem="bioconductor",spatial_deconvolved=TRUE,qc_complete=FALSE,candidate=TRUE,development_only=TRUE)
 list(tables=list(pixel_weights=tab,celltype_summary=summary),object=res,handoff_type="cell_proportions",ecosystem="bioconductor",state=list(front_end_ecosystem="bioconductor",spatial_deconvolved=TRUE,qc_complete=FALSE),metadata=meta,method=method,packages=c("spacexr","SpatialExperiment","SummarizedExperiment"),input_files=list(input=a$spatial,reference=a$reference),ready=FALSE)
}

spd_qc <- function(res) {
 m<-res$metadata
 list(
  os_qc_rule("SPD-01","Candidate spatial deconvolution",TRUE,"blocker","Scientific and production review pending.","Do not publish candidate results."),
  os_qc_rule("SPD-02","Pixels removed by engine filters",m$n_pixels_kept<m$n_pixels_input,"warning","The engine dropped pixels below its UMI or gene filters; they have no proportions.","Report the number removed and the --umi-min used."),
  os_qc_rule("SPD-03","Rejected pixels",m$n_rejected>0L,"warning","Some pixels were rejected by RCTD and carry zero weights.","Exclude them from any proportion summary."),
  os_qc_rule("SPD-04","Reference cell types dropped",length(m$ref_types_dropped)>0L,"warning",paste("Reference types removed by the engine:",paste(m$ref_types_dropped,collapse=", ")),"Check --ref-n-cells-min and the reference labels."),
  os_qc_rule("SPD-05","Proportions are not cell counts",TRUE,"info","Weights are model proportions per pixel; pixel size and cell number are not modelled.","Do not report them as cell counts or densities."))
}

spd_render <- function(res, out, module) {
 m<-res$metadata;d<-res$tables$pixel_weights
 cap<-paste(m$method,sprintf("%d pixels drawn; colour is the cell type with the largest weight, rejected pixels are labelled rejected.",nrow(d)))
 p<-os_diag_xy(d,x="x",y="y",kind="points",group="dominant_type",xlab=m$coord_names[1],ylab=m$coord_names[2],caption=cap,figure_type="spatial_dominant_celltype",journal=m$journal)
 p<-os_with_meta(p,counts=list(pixels=nrow(d),rejected=m$n_rejected,input=m$n_pixels_input))
 os_finalize_figure(p,file.path(out,"figures/dominant_celltype"),root=out)
}

SPEC<-os_arg_spec(usage="Rscript run_spatial_deconv.R --spatial <rds> --reference <rds> --cell-type-col <col> --mode doublet|multi|full --development-mode --seed <int> --outdir <dir>",description="spacexr RCTD cell-type deconvolution of spatial pixels against a single-cell reference",flags=list(
 os_flag("spatial","path",required=TRUE,must_exist=TRUE,help="rds SpatialExperiment with raw integer counts and spatial coordinates"),
 os_flag("reference","path",required=TRUE,must_exist=TRUE,help="rds SummarizedExperiment or SingleCellExperiment of raw counts with cell-type labels"),
 os_flag("cell-type-col","string",required=TRUE,help="Reference colData column that holds the cell-type label"),
 os_flag("mode","enum",required=TRUE,values=c("doublet","multi","full"),help="RCTD mode: up to two types, several types or unrestricted per pixel"),
 os_flag("umi-min","int",default=100L,range=c(0,1000000000),help="Minimum UMI per pixel kept by the engine"),
 os_flag("ref-n-cells-min","int",default=25L,range=c(1,1000000),help="Minimum reference cells per cell type"),
 os_flag("max-cores","int",default=1L,range=c(1,64),help="Worker processes for runRctd"),
 os_flag("max-multi-types","int",default=4L,range=c(1,20),help="Maximum types per pixel in multi mode"),
 os_flag("confidence-threshold","num",default=5,range=c(0,1000000),help="Likelihood change that makes a type call confident"),
 os_flag("doublet-threshold","num",default=20,range=c(0,1000000),help="Penalty for calling a doublet instead of a singlet"),
 os_flag("journal","enum",default="nature",values=c("nature","cell","science","generic"),help="Figure preset"),
 os_flag("study-contract","path",must_exist=TRUE,help="Validated study contract"),
 os_flag("development-mode","bool",required=FALSE,help="Explicit candidate run"),
 os_flag("seed","int",required=TRUE,range=c(0,2147483646),help="Reproducible seed"),
 os_flag("outdir","path",required=TRUE,help="Empty output directory"),
 os_flag("spec","path",required=FALSE,must_exist=TRUE,help="Resolved replay spec")))
a<-os_parse_args(SPEC,os_spec_argv(commandArgs(trailingOnly=TRUE)));if(isTRUE(a$help)){os_print_help(SPEC);quit(status=0)}
if(!isTRUE(a[["development-mode"]]))stop("OS_MODULE_UNSEALED: candidate requires --development-mode",call.=FALSE)
if(dir.exists(a$outdir)&&length(list.files(a$outdir,all.files=TRUE,no..=TRUE)))stop("OS_OUTPUT_EXISTS: output must be empty",call.=FALSE)
set.seed(a$seed);options(omicstat.journal=a$journal);dir.create(a$outdir,recursive=TRUE,showWarnings=FALSE);elog<-os_engine_log_new(a$outdir)
res<-os_engine_capture(spd_compute(a),"compute",elog)
os_engine_capture(os_module_finish(res,a,"spatial-deconv",basename(.this),SPEC,qc_rows=spd_qc(res),figures_fn=spd_render,objects=list(proportions=list(value=res$tables$pixel_weights,type="cell_proportions"),rctd=list(value=res$object,type="SummarizedExperiment"),metadata=list(value=res$metadata,type="development_model_metadata"))),"render",elog)
