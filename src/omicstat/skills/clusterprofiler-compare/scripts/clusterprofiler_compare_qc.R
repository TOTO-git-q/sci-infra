# CX-04 blocks when, for any list, fewer than half of its eligible background IDs
# map to the selected OrgDb: --organism or --key-type does not match the input.
# User-supplied collections have no OrgDb mapping.
CX_MIN_MAPPED_FRACTION <- 0.5

cx_mapping <- function(x,a,orgdb) {
  if (identical(a$database,"custom")) return(NULL)
  mapped <- AnnotationDbi::keys(orgdb$db,keytype=a[["key-type"]])
  data.frame(group=x$metadata$group,n_candidate=vapply(x$backgrounds,length,integer(1)),
             n_mapped=vapply(x$backgrounds,function(z) sum(z %in% mapped),integer(1)),
             organism=a$organism,key_type=a[["key-type"]],stringsAsFactors=FALSE,row.names=NULL)
}

cx_qc <- function(r,x,elog,mapping=NULL) {
  tab <- r$raw
  rows <- list(
    os_qc_rule("CX-01","selection populations",!x$same_population,"warning",
      "Lists have different eligible populations; enrichment was computed separately, without a shared-universe comparison plot.",
      "Interpret each list against its own background; do not compare P values as a test of between-list differences.",r$mode),
    os_qc_rule("CX-02","BH threshold",!any(!is.na(tab$p.adjust)&tab$p.adjust<0.05),"info",
      "No tested term reaches BH adjusted P < 0.05.","Report the full tested table.",sprintf("%d rows",nrow(tab))),
    os_qc_rule("CX-03","engine warnings",os_engine_counts(elog)[["warning"]]>0,"warning",
      "The package emitted a warning.","Read qc/engine_warnings.csv."),
    os_qc_rule("CX-04","mapped background",!is.null(mapping)&&any(mapping$n_mapped<CX_MIN_MAPPED_FRACTION*mapping$n_candidate),"blocker",
      "Fewer than half of a list's eligible background IDs map to the selected OrgDb; the organism or ID type does not match the input.",
      if (is.null(mapping)) "" else sprintf("Check --organism (human or mouse; now %s) and --key-type (now %s) against the input IDs, then rerun.",mapping$organism[1],mapping$key_type[1]),
      if (is.null(mapping)) "user-supplied collection; no OrgDb mapping" else
        paste(sprintf("%s %d/%d mapped",mapping$group,mapping$n_mapped,mapping$n_candidate),collapse="; ")))
  os_qc_finalize(rows,read_first="tables/enrichment_full.csv")
}
