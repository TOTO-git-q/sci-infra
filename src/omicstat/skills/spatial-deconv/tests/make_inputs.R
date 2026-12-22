a<-commandArgs(TRUE);out<-a[1];dir.create(out,recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(SpatialExperiment);library(SummarizedExperiment)})
# spacexr ships a small simulated spatial dataset with a labelled reference (data(rctdSim)).
utils::data("rctdSim",package="spacexr",envir=environment())
sp<-SpatialExperiment::SpatialExperiment(assays=list(counts=rctdSim$spatial_rna_counts),spatialCoords=rctdSim$spatial_rna_coords)
ref<-SummarizedExperiment::SummarizedExperiment(assays=list(counts=rctdSim$reference_counts),colData=rctdSim$reference_cell_types)
saveRDS(sp,file.path(out,"spatial.rds"));saveRDS(ref,file.path(out,"reference.rds"))
# refusal fixtures
one<-ref;SummarizedExperiment::colData(one)$cell_type<-"only";saveRDS(one,file.path(out,"reference-one-type.rds"))
frac<-sp;m<-as.matrix(SummarizedExperiment::assay(frac,"counts"));m[1,1]<-0.5;SummarizedExperiment::assay(frac,"counts")<-m;saveRDS(frac,file.path(out,"spatial-fractional.rds"))
saveRDS(ref,file.path(out,"not-spatial.rds"))
