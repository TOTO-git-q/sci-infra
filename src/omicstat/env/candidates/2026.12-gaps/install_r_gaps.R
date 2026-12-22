# install_r_gaps.R -- add the 2026.12 gap packages on top of the sealed omicstat-r image and prove the result.
#   Rscript install_r_gaps.R <r_addons_lock.csv>
# Roots are installed from the Bioconductor 3.23 repositories (the dated CRAN snapshot is already set in
# Rprofile.site); the closure must equal the lock exactly and no earlier package may change. ASCII only.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("usage: install_r_gaps.R <r_addons_lock.csv>", call. = FALSE)
lock <- utils::read.csv(args[1], stringsAsFactors = FALSE)
roots <- c("scDblFinder", "celda", "SoupX", "ChIPseeker", "DiffBind", "Signac",
           "TxDb.Hsapiens.UCSC.hg38.knownGene", "TxDb.Mmusculus.UCSC.mm10.knownGene",
           "spacexr", "xgboost", "GenomeInfoDb")
snapshot <- function() {
  ip <- installed.packages(fields = "Version")
  ip <- ip[!duplicated(ip[, "Package"]), , drop = FALSE]
  stats::setNames(unname(ip[, "Version"]), unname(ip[, "Package"]))
}
before <- snapshot()
if (any(lock$package %in% names(before))) {
  stop(sprintf("OS_ENV_LAYER_FAILED: already installed before the layer: %s",
               paste(intersect(lock$package, names(before)), collapse = ", ")), call. = FALSE)
}
BiocManager::install(roots, version = "3.23", ask = FALSE, update = FALSE)
after <- snapshot()
added <- setdiff(names(after), names(before))
changed <- names(before)[!is.na(after[names(before)]) & after[names(before)] != before]
lost <- setdiff(names(before), names(after))
bad_version <- lock$package[is.na(after[lock$package]) | after[lock$package] != lock$version]
problems <- c(
  if (length(changed)) paste("changed:", paste(changed, collapse = ", ")),
  if (length(lost)) paste("lost:", paste(lost, collapse = ", ")),
  if (length(setdiff(added, lock$package))) paste("not in lock:", paste(setdiff(added, lock$package), collapse = ", ")),
  if (length(bad_version)) paste("missing or wrong version:", paste(bad_version, collapse = ", ")))
if (length(problems)) stop(paste0("OS_ENV_LAYER_FAILED: ", paste(problems, collapse = "; ")), call. = FALSE)
cat(sprintf("2026.12-gaps: %d packages added, %d earlier packages unchanged\n", length(added), length(before)))
