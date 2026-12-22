# CO-01 is a blocker when fewer than half of the eligible IDs map to the selected
# OrgDb: --organism or --key-type then does not match the input (for example mouse
# IDs tested against org.Hs.eg.db) and the enrichment describes the wrong genes.
CO_MIN_MAPPED_FRACTION <- 0.5

co_qc <- function(r, a, elog) {
  custom <- identical(a$database, "custom")
  low <- !custom && r$n_mapped_background < CO_MIN_MAPPED_FRACTION * r$n_candidate
  rows <- list(
    os_qc_rule("CO-01", "mapped background", r$n_mapped_background < r$n_candidate, if (low) "blocker" else "warning",
               if (custom) "Some eligible IDs are not annotated to any user-supplied gene set." else if (low)
                 sprintf("Fewer than half of the eligible IDs map to the %s OrgDb; the organism or ID type does not match the input.", a$organism) else
                 "Some eligible IDs did not map to the pinned OrgDb.",
               if (custom) "Check the input key type and the user GMT identifiers." else if (low)
                 sprintf("Check --organism (human or mouse; now %s) and --key-type (now %s) against the input IDs, then rerun.", a$organism, a[["key-type"]]) else
                 "Check the input key type and annotation version.",
               sprintf("%d/%d mapped", r$n_mapped_background, r$n_candidate)),
    os_qc_rule("CO-02", "adjusted P", !any(!is.na(r$raw$p.adjust) & r$raw$p.adjust < a$alpha), "info",
               "No tested GO term reaches the specified BH threshold.", "Report the full tested table and smallest adjusted P.",
               sprintf("%d tested", nrow(r$raw))),
    os_qc_rule("CO-03", "engine warnings", os_engine_counts(elog)[["warning"]] > 0, "warning",
               "The package emitted a warning.", "Read qc/engine_warnings.csv."))
  os_qc_finalize(rows, read_first = "tables/enrichment_full.csv")
}
