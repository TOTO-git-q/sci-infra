# CG-04 blocks when fewer than half of the ranked IDs map to the selected OrgDb:
# --organism or --key-type does not match the ranking (for example mouse IDs
# ranked against org.Hs.eg.db).  User-supplied collections have no OrgDb mapping.
CG_MIN_MAPPED_FRACTION <- 0.5

cg_mapping <- function(x,a,orgdb) {
  if (identical(a$database,"custom")) return(NULL)
  mapped <- AnnotationDbi::keys(orgdb$db,keytype=a[["key-type"]])
  list(n_ranked=length(x$scores),n_mapped=sum(names(x$scores) %in% mapped))
}

cg_qc <- function(r,a,elog,mapping=NULL) {
  rows <- list(
    os_qc_rule("CG-01","ranked scores",anyNA(r$raw$pvalue),"warning",
               "Some tested sets have no estimable P value.","Inspect enrichment_full.csv and engine warnings.",
               sprintf("%d/%d P values missing",sum(is.na(r$raw$pvalue)),nrow(r$raw))),
    os_qc_rule("CG-02","BH threshold",!any(!is.na(r$raw$p.adjust)&r$raw$p.adjust<a$alpha),"info",
               "No tested set reaches the main BH threshold.","Report full table and smallest adjusted P.",
               sprintf("%d terms tested",nrow(r$raw))),
    os_qc_rule("CG-03","engine warnings",os_engine_counts(elog)[["warning"]]>0,"warning",
               "The package emitted a warning.","Read qc/engine_warnings.csv."),
    os_qc_rule("CG-04","mapped ranked IDs",!is.null(mapping)&&mapping$n_mapped<CG_MIN_MAPPED_FRACTION*mapping$n_ranked,"blocker",
               "Fewer than half of the ranked IDs map to the selected OrgDb; the organism or ID type does not match the ranking.",
               sprintf("Check --organism (human or mouse; now %s) and --key-type (now %s) against the ranked IDs, then rerun.",a$organism,a[["key-type"]]),
               if (is.null(mapping)) "user-supplied collection; no OrgDb mapping" else sprintf("%d/%d mapped",mapping$n_mapped,mapping$n_ranked)))
  os_qc_finalize(rows,read_first="tables/enrichment_full.csv")
}
