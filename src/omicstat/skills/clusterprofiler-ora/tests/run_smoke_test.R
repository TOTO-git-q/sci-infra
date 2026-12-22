# requires: clusterProfiler, DOSE, org.Hs.eg.db, org.Mm.eg.db, GO.db, jsonlite, digest
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
mdir <- dirname(here); suite <- normalizePath(file.path(mdir, "..", ".."))
source(file.path(suite, "skills", "_shared", "scripts", "module_kit.R"))
source(file.path(suite, "skills", "_shared", "scripts", "calls_check.R"))
source(file.path(suite, "skills", "_shared", "scripts", "handoff.R"))
fail <- character()
check <- function(ok, msg) { cat(if (isTRUE(ok)) "PASS: " else "FAIL: ", msg, "\n", sep = ""); if (!isTRUE(ok)) fail <<- c(fail, msg) }
reg <- file.path(mdir, "scripts", "calls_registry.json")
scripts <- list.files(file.path(mdir, "scripts"), pattern = "[.]R$", full.names = TRUE)
check(check_calls(scripts, reg)$ok, "call registry")
check(check_default_drift(reg)$ok, "container formals")
for (nm in c("check_defaults.py", "check_flag_docs.py", "lint_r.py")) {
  cmd <- c(file.path(suite, "tools", nm), if (nm == "lint_r.py") file.path(mdir, "scripts") else mdir)
  z <- suppressWarnings(system2("python3", shQuote(cmd), stdout = TRUE, stderr = TRUE))
  check(is.null(attr(z, "status")) || attr(z, "status") == 0L, paste(nm, paste(z, collapse = " | ")))
}
tmp <- Sys.getenv("OMICSTAT_TEST_TMP", file.path(tempdir(), "ora_smoke"))
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
data(geneList, package = "DOSE")
selected <- names(geneList)[abs(geneList) > 2]
universe <- names(geneList)
input <- file.path(tmp, "selected.csv"); bg <- file.path(tmp, "eligible.csv")
write.csv(data.frame(feature_id = selected), input, row.names = FALSE)
write.csv(data.frame(feature_id = universe), bg, row.names = FALSE)
entry <- file.path(mdir, "scripts", "run_clusterprofiler_ora.R")
run <- function(args) suppressWarnings(system2("Rscript", shQuote(c(entry, args)), stdout = TRUE, stderr = TRUE))
status <- function(z) attr(z, "status") %||% 0L
den <- function(z) as.integer(vapply(strsplit(as.character(z), "/", fixed = TRUE), `[`, "", 2))
# Independent direct call (replay anchor): same arguments as the PACK C DOSE
# example with the frozen BP preset and explicit eligible background.
direct <- function(ont, pool) clusterProfiler::enrichGO(gene = selected, OrgDb = org.Hs.eg.db::org.Hs.eg.db,
  keyType = "ENTREZID", ont = ont, pvalueCutoff = 1, pAdjustMethod = "BH", universe = universe,
  qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500, readable = FALSE, pool = pool)
one <- file.path(tmp, "anchor")
base <- c("--input", input, "--universe", bg, "--selection-rule", "abs(DOSE geneList)>2")
z <- run(c(base, "--outdir", one)); check(status(z) == 0L, paste("DOSE anchor run", paste(z, collapse = " | ")))
if (status(z) == 0L) {
  actual <- read.csv(file.path(one, "tables", "enrichment_full.csv"), check.names = FALSE)
  # Replay anchor: the PACK's DOSE geneList selection is rerun in this session.
  expected <- direct("BP", FALSE)
  ref <- as.data.frame(expected)
  check(nrow(actual) == nrow(ref) && identical(actual$ID, ref$ID) &&
          isTRUE(all.equal(actual$p.adjust, ref$p.adjust, tolerance = 1e-14)),
        sprintf("DOSE replay anchor: %d tested terms; first %s padj %.12g", nrow(ref), ref$ID[1], ref$p.adjust[1]))
  check(all(c("pvalue", "p.adjust", "qvalue", "significant_bh05", "test_family") %in% names(actual)), "full p/q/BH columns and test family")
  counts <- jsonlite::read_json(file.path(one, "results", "clusterprofiler_ora_results.json"), simplifyVector = TRUE)
  check(counts$n_candidate_background == 12495 && counts$n_effective_background == 11525 &&
          counts$n_input == 207 && counts$n_effective_input == 194, "candidate and effective GO universe counts")
  fam <- read.csv(file.path(one, "tables", "test_families.csv"), stringsAsFactors = FALSE)
  check(nrow(fam) == 1 && fam$test_family == "GO BP" && fam$n_effective_input == 194 && fam$n_effective_background == 11525 &&
          fam$n_tested_terms == 2588, "BP: one testing family 194/11525, 2588 terms")
  # F2: original IDs kept; symbol map and readable table agree with setReadable (PACK T path).
  check(all(grepl("^[0-9/]+$", actual$geneID)), "full table keeps original ENTREZID geneID")
  smap <- read.csv(file.path(one, "tables", "gene_symbol_map.csv"), stringsAsFactors = FALSE, colClasses = "character")
  check(nrow(smap) == 207 && identical(smap$feature_id, selected), "symbol map covers all 207 selected IDs in input order")
  rd <- as.data.frame(enrichit::setReadable(expected, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID"))
  readable <- read.csv(file.path(one, "tables", "enrichment_full_symbols.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  m <- match(readable$term_id, rd$ID)
  same_sets <- all(!is.na(m)) && all(mapply(function(a1, b1) setequal(strsplit(a1, "/", fixed = TRUE)[[1]], strsplit(b1, "/", fixed = TRUE)[[1]]),
                                            readable$geneID_symbol, rd$geneID[m]))
  check(nrow(readable) == nrow(actual) && identical(readable$geneID, actual$geneID) && same_sets,
        "enrichment_full_symbols: per-term symbols equal enrichit::setReadable on the direct call")
  # F3: software/annotation releases from the actual run in Methods, JSON and provenance.
  prov <- jsonlite::read_json(file.path(one, "provenance", "provenance.json"), simplifyVector = TRUE)
  sw <- counts$software
  pv <- function(p) as.character(utils::packageVersion(p))
  gm <- AnnotationDbi::metadata(GO.db::GO.db)
  check(identical(sw$clusterProfiler, pv("clusterProfiler")) && identical(sw$enrichit, pv("enrichit")) &&
          identical(sw$GO.db, pv("GO.db")) && identical(sw$org.Hs.eg.db, pv("org.Hs.eg.db")) &&
          identical(sw$GO_source_date, gm$value[gm$name == "GOSOURCEDATE"]) &&
          identical(sw$enrichment_function, "clusterProfiler::enrichGO"),
        sprintf("JSON software: clusterProfiler %s, enrichit %s, GO.db %s (GO %s), org.Hs.eg.db %s",
                sw$clusterProfiler, sw$enrichit, sw$GO.db, sw$GO_source_date, sw$org.Hs.eg.db))
  check(all(vapply(c("clusterProfiler", "enrichit", "GO.db", "org.Hs.eg.db"), function(p) identical(prov$packages[[p]], sw[[p]]), logical(1))) &&
          identical(prov$software, sw), "provenance packages and software agree with JSON")
  draft <- paste(readLines(file.path(one, "draft", "methods_results.md"), warn = FALSE), collapse = "\n")
  need <- c(sprintf("enrichGO function of clusterProfiler %s", sw$clusterProfiler), sprintf("enrichit %s", sw$enrichit),
            sprintf("GO.db %s (Gene Ontology release %s)", sw$GO.db, sw$GO_source_date), sprintf("org.Hs.eg.db %s", sw$org.Hs.eg.db),
            "194 selected genes remained in the GO input and 11525 genes in the GO testing universe",
            "adjusted by BH over all 2588 tested terms as one family", "12495 genes", "Nominal P and q-value calculation cutoffs were both 1",
            "No term simplification was applied.")
  check(all(vapply(need, grepl, logical(1), x = draft, fixed = TRUE)), paste("Methods text:", paste(need[!vapply(need, grepl, logical(1), x = draft, fixed = TRUE)], collapse = " | ")))
  check(file.exists(file.path(one, "figures", "ora_dotplot.figure_spec.json")), "figure specification")
  replay <- file.path(tmp, "replay")
  z <- run(c("--spec", file.path(one, "provenance", "resolved_spec.json"), "--outdir", replay))
  check(status(z) == 0L, "resolved spec replay")
  if (status(z) == 0L) check(identical(readBin(file.path(one,"tables","enrichment_full.csv"),"raw",n=1e8),
                                   readBin(file.path(replay,"tables","enrichment_full.csv"),"raw",n=1e8)), "byte-identical replay table")
  if (status(z) == 0L) check(identical(readBin(file.path(one,"figures","ora_dotplot.png"),"raw",n=1e8),
                                   readBin(file.path(replay,"figures","ora_dotplot.png"),"raw",n=1e8)), "byte-identical replay PNG")
  if (identical(Sys.getenv("OMICSTAT_WRITE_GOLDEN"), "1"))
    os_golden_write(mdir, one, c("tables/enrichment_full.csv", "tables/test_families.csv", "tables/gene_symbol_map.csv",
                                 "tables/enrichment_full_symbols.csv", "results/clusterprofiler_ora_results.json",
                                 "figures/ora_dotplot.figure_spec.json"))
  g <- os_golden_check(mdir, one)
  check(g$status %in% c("PASS", "SKIP"), paste("golden", g$status, paste(g$problems, collapse = ",")))
}

# ---- F1 / contract (d): GO ALL, pool FALSE and pool TRUE ----
all_run <- function(pool, want) {
  out <- file.path(tmp, paste0("all_pool_", pool))
  z <- run(c(base, "--ontology", "ALL", "--pool", pool, "--outdir", out))
  check(status(z) == 0L, paste("ALL pool", pool, "legal run", paste(tail(z, 3), collapse = " | ")))
  if (status(z) != 0L) return(invisible(NULL))
  tab <- read.csv(file.path(out, "tables", "enrichment_full.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  fam <- read.csv(file.path(out, "tables", "test_families.csv"), stringsAsFactors = FALSE)
  js <- jsonlite::read_json(file.path(out, "results", "clusterprofiler_ora_results.json"), simplifyVector = TRUE)
  check(identical(fam$test_family, want$family) && identical(fam$n_effective_input, want$input) &&
          identical(fam$n_effective_background, want$background) && identical(fam$n_tested_terms, want$tested),
        sprintf("ALL pool %s families %s: input %s, background %s, tested %s", pool, paste(fam$test_family, collapse = "/"),
                paste(fam$n_effective_input, collapse = "/"), paste(fam$n_effective_background, collapse = "/"),
                paste(fam$n_tested_terms, collapse = "/")))
  k <- match(tab$test_family, fam$test_family)
  check(!anyNA(k) && all(den(tab$GeneRatio) == fam$n_effective_input[k]) && all(den(tab$BgRatio) == fam$n_effective_background[k]),
        paste("ALL pool", pool, "every term keeps its own family's GeneRatio/BgRatio denominators"))
  d <- as.data.frame(direct("ALL", identical(pool, "TRUE")))
  check(identical(tab$ID, d$ID) && identical(tab$GeneRatio, d$GeneRatio) && identical(tab$BgRatio, d$BgRatio) &&
          isTRUE(all.equal(tab$p.adjust, d$p.adjust, tolerance = 1e-14)), paste("ALL pool", pool, "replay equals direct enrichGO"))
  # Multiple-testing scope, independently recomputed from the direct call.
  fam_of <- if (identical(pool, "FALSE")) as.character(d$ONTOLOGY) else rep("all", nrow(d))
  bh <- stats::ave(d$pvalue, fam_of, FUN = function(p) stats::p.adjust(p, method = "BH"))
  check(max(abs(bh - d$p.adjust)) < 1e-14, paste("ALL pool", pool, "p.adjust is BH within", if (identical(pool, "FALSE")) "each ontology" else "the pooled collection"))
  if (identical(pool, "FALSE")) {
    check(is.null(js$n_effective_input) && is.null(js$n_effective_background) && nrow(js$test_families) == 3,
          "ALL pool FALSE: no single effective denominator reported; per-ontology table in JSON")
    check(max(abs(stats::p.adjust(d$pvalue, method = "BH") - d$p.adjust)) > 1e-3, "ALL pool FALSE: pooled BH would differ (families matter)")
  }
  draft <- paste(readLines(file.path(out, "draft", "methods_results.md"), warn = FALSE), collapse = "\n")
  check(all(vapply(want$text, grepl, logical(1), x = draft, fixed = TRUE)), paste("ALL pool", pool, "Methods state per-family denominators and BH scope"))
  if (file.exists(file.path(out, "figures", "ora_dotplot.figure_spec.json"))) {
    spec <- paste(readLines(file.path(out, "figures", "ora_dotplot.figure_spec.json"), warn = FALSE), collapse = "\n")
    check(grepl(want$caption, spec, fixed = TRUE), paste("ALL pool", pool, "figure caption states the testing families"))
  }
}
all_run("FALSE", list(family = c("GO BP", "GO CC", "GO MF"), input = c(194L, 201L, 193L), background = c(11525L, 11914L, 11822L),
                      tested = c(2588L, 292L, 478L),
                      text = c("BP: 194 input genes of a 11525-gene background; CC: 201 input genes of a 11914-gene background; MF: 193 input genes of a 11822-gene background",
                               "adjusted by BH within each ontology separately", "By ontology: BP 154 of 2588; CC 27 of 292; MF 15 of 478"),
                      caption = "Ontologies were tested and BH-adjusted separately (pool = FALSE): BP input 194 / background 11525; CC input 201 / background 11914; MF input 193 / background 11822."))
all_run("TRUE", list(family = "GO ALL pooled", input = 204L, background = 12112L, tested = 3358L,
                     text = c("With pool = TRUE, BP, CC and MF terms formed one collection: 204 selected genes remained in the GO input and 12112 genes",
                              "adjusted by BH over all 3358 tested terms as one family"),
                     caption = "BP, CC and MF were pooled into one test (input 204, background 12112) and one BH family."))

# ---- F2: simplify relation (S1 P-3) on CC (292 terms) and on ALL (per ontology) ----
simp_run <- function(tag, extra, ont, pool) {
  out <- file.path(tmp, paste0("simplify_", tag))
  z <- run(c(base, extra, "--simplify", "--outdir", out))
  check(status(z) == 0L, paste("simplify", tag, "run", paste(tail(z, 3), collapse = " | ")))
  if (status(z) != 0L) return(invisible(NULL))
  full <- read.csv(file.path(out, "tables", "enrichment_full.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  disp <- read.csv(file.path(out, "tables", "enrichment_simplified_display.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  rel <- read.csv(file.path(out, "tables", "simplify_relation.csv"), stringsAsFactors = FALSE)
  js <- jsonlite::read_json(file.path(out, "results", "clusterprofiler_ora_results.json"), simplifyVector = TRUE)
  mins <- as.integer(extra[match("--min-size", extra) + 1]); if (is.na(mins)) mins <- 10L
  d <- clusterProfiler::enrichGO(gene = selected, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID", ont = ont,
    pvalueCutoff = 1, pAdjustMethod = "BH", universe = universe, qvalueCutoff = 1, minGSSize = mins, maxGSSize = 500,
    readable = FALSE, pool = pool)
  s <- as.data.frame(clusterProfiler::simplify(x = d, cutoff = 0.7, by = "p.adjust", select_fun = min, measure = "Wang", semData = NULL))
  check(identical(disp$ID, s$ID) && nrow(full) == nrow(as.data.frame(d)),
        sprintf("simplify %s: display = direct clusterProfiler::simplify (%d -> %d terms); full table kept (%d rows)", tag, nrow(full), nrow(s), nrow(full)))
  check(nrow(rel) == nrow(full) - nrow(disp) && setequal(c(rel$merged_term, disp$ID), full$ID) && !any(rel$merged_term %in% disp$ID),
        sprintf("simplify %s: %d merged terms + %d retained = all tested terms", tag, nrow(rel), nrow(disp)))
  check(all(rel$representative_term %in% full$ID) && all(rel$representative_padj <= rel$merged_padj) &&
          all(rel$wang_similarity_to_anchor > 0.7) && identical(rel$representative_retained, rel$representative_term %in% disp$ID),
        sprintf("simplify %s: each merged term has a representative with smaller-or-equal padj in a > 0.7 group (%d representatives retained)",
                tag, sum(rel$representative_retained)))
  check(isTRUE(js$simplify$applied) && js$simplify$n_terms == nrow(full) && js$simplify$n_retained == nrow(disp) &&
          js$simplify$n_merged == nrow(rel) && identical(js$simplify$measure, "Wang") && js$simplify$cutoff == 0.7,
        sprintf("simplify %s: JSON rule and counts (similarity %s)", tag, js$simplify$similarity_source))
  draft <- paste(readLines(file.path(out, "draft", "methods_results.md"), warn = FALSE), collapse = "\n")
  check(grepl(sprintf("reduced %d tested terms to %d representative terms; the %d merged terms", nrow(full), nrow(disp), nrow(rel)), draft, fixed = TRUE) &&
          grepl("tables/simplify_relation.csv", draft, fixed = TRUE), paste("simplify", tag, "Methods state rule and relation"))
  if (identical(ont, "ALL")) check(setequal(unique(rel$ontology), c("BP", "CC", "MF")), paste("simplify", tag, "relation per ontology"))
}
simp_run("CC", c("--ontology", "CC"), "CC", FALSE)
simp_run("ALL", c("--ontology", "ALL", "--pool", "FALSE", "--min-size", "200"), "ALL", FALSE)

no_bg <- run(c("--input", input, "--outdir", file.path(tmp,"missing")))
check(status(no_bg) != 0L && any(grepl("OS_MISSING_PARAMETER", no_bg)), "missing universe typed refusal")
missing_ref <- run(c(base, "--database", "KEGG", "--outdir", file.path(tmp,"ref_missing")))
check(status(missing_ref) != 0L && any(grepl("OS_REFDATA_MISSING", missing_ref)), "missing offline KEGG typed refusal")
all_no_pool <- run(c(base, "--ontology", "ALL", "--outdir", file.path(tmp,"all_no_pool")))
check(status(all_no_pool) != 0L && any(grepl("OS_MISSING_PARAMETER", all_no_pool)), "ALL requires explicit pool")
up <- file.path(tmp, "upstream"); dir.create(file.path(up, "objects"), recursive = TRUE, showWarnings = FALSE)
ft <- file.path(up, "objects", "feature_table.csv")
write.csv(data.frame(feature_id = universe, padj = ifelse(universe %in% selected, 0.01, 1)), ft, row.names = FALSE)
write_handoff(up, "dose-fixture", "deseq2-wald", "1.1.0", objects = list(feature_table = list(path = ft, type = "feature_table")))
from <- file.path(tmp, "from_run")
z <- run(c("--from-run", up, "--outdir", from))
check(status(z) == 0L, "from-run with finite padj eligibility")
if (status(z) == 0L && exists("actual")) {
  fr <- read.csv(file.path(from, "tables", "enrichment_full.csv"), check.names = FALSE)
  check(identical(fr$ID, actual$ID) && isTRUE(all.equal(fr$p.adjust, actual$p.adjust, tolerance = 1e-14)), "from-run matches direct input")
}
write("tamper", ft, append = TRUE)
tampered <- run(c("--from-run", up, "--outdir", file.path(tmp,"tampered")))
check(status(tampered) != 0L && any(grepl("OS_HANDOFF_MISMATCH", tampered)), "tampered handoff refused")

# ---- user-supplied gene sets: --database custom (CONVENTIONS "User-supplied gene-set collections") ----
# Synthetic KEGG-like GMT built from DOSE geneList IDs (hsa04110-style and one
# KEGG_ term ID); replayed against a direct clusterProfiler::enricher call.
source(file.path(suite, "skills", "_shared", "tests", "user_genesets_testkit.R"))
ugs_sets <- ugs_kegg_like_sets(selected, setdiff(universe, selected))
ugs <- ugs_fixture(file.path(tmp, "ora_user_sets"), ugs_sets, "ENTREZID", lowfn = function(i) as.character(990000000 + i))
cbase <- c(base, "--database", "custom", "--gene-sets", ugs$gmt)
cu <- file.path(tmp, "ora_custom_anchor")
z <- run(c(cbase, "--gene-sets-provenance", ugs$prov, "--outdir", cu))
check(status(z) == 0L, paste("custom: user GMT ORA run", paste(tail(z, 3), collapse = " | ")))
if (status(z) == 0L) {
  ct <- read.csv(file.path(cu, "tables", "enrichment_full.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  t2g <- data.frame(term = rep(names(ugs_sets), lengths(ugs_sets)), gene = unlist(ugs_sets, use.names = FALSE))
  t2n <- data.frame(term = names(ugs_sets), name = unname(ugs_descriptions(ugs_sets)))
  dref <- as.data.frame(clusterProfiler::enricher(gene = selected, pvalueCutoff = 1, pAdjustMethod = "BH", universe = universe,
    minGSSize = 10, maxGSSize = 500, qvalueCutoff = 1, gson = NULL, TERM2GENE = t2g, TERM2NAME = t2n))
  check(identical(ct$ID, dref$ID) && identical(ct$GeneRatio, dref$GeneRatio) && identical(ct$BgRatio, dref$BgRatio) &&
          isTRUE(all.equal(ct$p.adjust, dref$p.adjust, tolerance = 1e-14)),
        sprintf("custom: replay equals direct enricher (%d sets; first %s padj %.6g)", nrow(dref), dref$ID[1], dref$p.adjust[1]))
  check(all(c("hsa04110", "KEGG_APOPTOSIS") %in% ct$ID) && all(ct$database == "KEGG REST (user-supplied)") &&
          all(ct$test_family == "KEGG REST (user-supplied)"), "custom: KEGG-style term IDs kept; database label is the user's source")
  cf <- read.csv(file.path(cu, "tables", "test_families.csv"), stringsAsFactors = FALSE)
  check(nrow(cf) == 1L && cf$n_tested_terms == nrow(dref) && cf$n_effective_input == den(dref$GeneRatio[1]) &&
          cf$n_effective_background == den(dref$BgRatio[1]), "custom: one BH family with the enricher denominators")
  cj <- jsonlite::read_json(file.path(cu, "results", "clusterprofiler_ora_results.json"), simplifyVector = TRUE)
  check(identical(cj$database, "KEGG REST (user-supplied)") && is.null(cj$ontology) &&
          identical(cj$software$enrichment_function, "clusterProfiler::enricher") && identical(cj$refdata$id, "user_supplied"),
        "custom: results JSON names the user collection and enricher")
  ugs_check_recorded(check, cu, "custom ORA", length(ugs_sets))
  check(file.exists(file.path(cu, "figures", "ora_dotplot.png")) &&
          grepl("KEGG REST (user-supplied)", paste(readLines(file.path(cu, "figures", "ora_dotplot.figure_spec.json")), collapse = " "), fixed = TRUE),
        "custom: dot plot labelled with the user collection")
  crp <- file.path(tmp, "ora_custom_replay")
  z <- run(c("--spec", file.path(cu, "provenance", "resolved_spec.json"), "--outdir", crp))
  check(status(z) == 0L && identical(readBin(file.path(cu, "tables", "enrichment_full.csv"), "raw", n = 1e8),
                                     readBin(file.path(crp, "tables", "enrichment_full.csv"), "raw", n = 1e8)), "custom: byte-identical --spec replay")
}
ugs_refused(check, run(c(cbase, "--gene-sets-provenance", ugs$prov, "--key-type", "SYMBOL", "--outdir", file.path(tmp, "ora_custom_idtype"))),
            "OS_GENE_SET_ID_MISMATCH", "custom: gene-set ENTREZID vs --key-type SYMBOL")
ugs_refused(check, run(c(cbase, "--gene-sets-provenance", ugs$bad_sha, "--outdir", file.path(tmp, "ora_custom_sha"))),
            "OS_REFDATA_MISMATCH", "custom: sha256 differing from provenance")
ugs_refused(check, run(c(base, "--database", "custom", "--gene-sets", ugs$low, "--gene-sets-provenance", ugs$low_prov, "--outdir", file.path(tmp, "ora_custom_low"))),
            "OS_GENE_SET_LOW_OVERLAP", "custom: under 10% overlap with the universe")
ugs_refused(check, run(c(cbase, "--outdir", file.path(tmp, "ora_custom_noprov"))), "OS_MISSING_PARAMETER", "custom: no provenance and no explicit source/version/ID type")
ugs_refused(check, run(c(base, "--gene-sets", ugs$gmt, "--outdir", file.path(tmp, "ora_go_with_gmt"))), "OS_CONFLICTING_PARAMETERS", "custom: --gene-sets with the GO default")
check(any(grepl("--database custom", missing_ref, fixed = TRUE)), "KEGG without a local GMT explains the user-supplied route")
# ---- --organism mouse: org.Mm.eg.db GO and a mouse-species user GMT ----
mm_db <- org.Mm.eg.db::org.Mm.eg.db
mm_all <- sort(AnnotationDbi::keys(mm_db, keytype = "ENTREZID"))
mm_universe <- mm_all[seq(1L, length(mm_all), by = 6L)]
mm_immune <- unique(AnnotationDbi::select(mm_db, keys = "GO:0006955", keytype = "GOALL", columns = "ENTREZID")$ENTREZID)
mm_imm_in <- sort(intersect(mm_immune, mm_universe))
mm_other <- setdiff(mm_universe, mm_imm_in)
# every third member plus a thin sample of non-members, so no hypergeometric P underflows to 0
mm_selected <- c(mm_imm_in[seq(1L, length(mm_imm_in), by = 3L)], mm_other[seq(1L, length(mm_other), by = 100L)])
mm_in <- file.path(tmp, "mm_selected.csv"); mm_bg <- file.path(tmp, "mm_eligible.csv")
write.csv(data.frame(feature_id = mm_selected), mm_in, row.names = FALSE)
write.csv(data.frame(feature_id = mm_universe), mm_bg, row.names = FALSE)
mm_base <- c("--input", mm_in, "--universe", mm_bg, "--selection-rule", "mouse immune response GO:0006955 members", "--organism", "mouse")
mmo <- file.path(tmp, "mm_go")
z <- run(c(mm_base, "--outdir", mmo))
check(status(z) == 0L, paste("mouse GO ORA run", paste(tail(z, 3), collapse = " | ")))
if (status(z) == 0L) {
  mt <- read.csv(file.path(mmo, "tables", "enrichment_full.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  md <- as.data.frame(clusterProfiler::enrichGO(gene = mm_selected, OrgDb = mm_db, keyType = "ENTREZID", ont = "BP",
    pvalueCutoff = 1, pAdjustMethod = "BH", universe = mm_universe, qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500,
    readable = FALSE, pool = FALSE))
  check(nrow(mt) == nrow(md) && identical(mt$ID, md$ID) && isTRUE(all.equal(mt$p.adjust, md$p.adjust, tolerance = 1e-14)),
        sprintf("mouse: run equals direct enrichGO with org.Mm.eg.db (%d terms; first %s)", nrow(md), md$ID[1]))
  check("GO:0006955" %in% mt$ID[mt$p.adjust < 0.05], "mouse: the GO term used to build the selection is enriched")
  mj <- jsonlite::read_json(file.path(mmo, "results", "clusterprofiler_ora_results.json"), simplifyVector = TRUE)
  check(identical(mj$software$org.Mm.eg.db, as.character(utils::packageVersion("org.Mm.eg.db"))) && is.null(mj$software$org.Hs.eg.db) &&
          identical(mj$refdata$orgdb, "org.Mm.eg.db") && identical(mj$refdata$organism, "Mus musculus"),
        "mouse: JSON software and refdata name org.Mm.eg.db and Mus musculus")
  mdraft <- paste(readLines(file.path(mmo, "draft", "methods_results.md"), warn = FALSE), collapse = "\n")
  check(grepl(sprintf("org.Mm.eg.db %s", utils::packageVersion("org.Mm.eg.db")), mdraft, fixed = TRUE) && !grepl("org.Hs.eg.db", mdraft, fixed = TRUE),
        "mouse: Methods cite org.Mm.eg.db only")
  msym <- read.csv(file.path(mmo, "tables", "gene_symbol_map.csv"), stringsAsFactors = FALSE, colClasses = "character")
  check(mean(msym$mapping == "mapped") > 0.9 && any(grepl("[a-z]", msym$symbol[msym$mapping == "mapped"])), "mouse: symbols come from org.Mm.eg.db (mouse-case symbols)")
}
mm_keytype <- run(c(mm_base, "--key-type", "ENSEMBLPROT_NOT_A_TYPE", "--outdir", file.path(tmp, "mm_keytype")))
check(status(mm_keytype) != 0L && any(grepl("OS_INVALID_PARAMETER", mm_keytype)), "mouse: unsupported key type refused against org.Mm.eg.db")
mm_sets <- ugs_kegg_like_sets(mm_selected, setdiff(mm_universe, mm_selected))
mm_ugs <- ugs_fixture(file.path(tmp, "mm_user_sets"), mm_sets, "ENTREZID", species = "mmu", lowfn = function(i) as.character(990000000 + i))
mm_cu <- file.path(tmp, "mm_custom")
z <- run(c(mm_base, "--database", "custom", "--gene-sets", mm_ugs$gmt, "--gene-sets-provenance", mm_ugs$prov, "--outdir", mm_cu))
check(status(z) == 0L, paste("mouse custom GMT run", paste(tail(z, 3), collapse = " | ")))
if (status(z) == 0L) ugs_check_recorded(check, mm_cu, "mouse custom ORA", length(mm_sets), species = "Mus musculus")
hs_ugs <- ugs_fixture(file.path(tmp, "mm_human_sets"), mm_sets, "ENTREZID", species = "hsa", lowfn = function(i) as.character(990000000 + i))
ugs_refused(check, run(c(mm_base, "--database", "custom", "--gene-sets", hs_ugs$gmt, "--gene-sets-provenance", hs_ugs$prov, "--outdir", file.path(tmp, "mm_species"))),
            "OS_GENE_SET_SPECIES_MISMATCH", "mouse: a human GMT is refused for --organism mouse")
# CO-01: human DOSE IDs diluted with twice as many mouse Entrez IDs and tested as
# human -- under half of the background maps to org.Hs.eg.db, so the run is blocked.
q1 <- read.csv(file.path(one, "qc", "qc_results.csv"), stringsAsFactors = FALSE)
check(identical(q1$severity[q1$id == "CO-01"], "warning"), "CO-01 stays a warning for a well-mapped background")
mm_ids <- head(setdiff(AnnotationDbi::keys(org.Mm.eg.db::org.Mm.eg.db, keytype = "ENTREZID"), universe), 2L * length(universe))
low_bg <- file.path(tmp, "low_mapping_universe.csv")
write.csv(data.frame(feature_id = c(universe, mm_ids)), low_bg, row.names = FALSE)
low <- file.path(tmp, "low_mapping")
z <- run(c("--input", input, "--universe", low_bg, "--selection-rule", "abs(DOSE geneList)>2", "--outdir", low))
check(status(z) == 0L, paste("low-mapping run", paste(tail(z, 3), collapse = " | ")))
if (status(z) == 0L) {
  q <- read.csv(file.path(low, "qc", "qc_results.csv"), stringsAsFactors = FALSE)
  co1 <- q[q$id == "CO-01", ]
  check(nrow(co1) == 1L && co1$severity == "blocker" && isTRUE(as.logical(co1$blocking)) &&
        grepl("--organism", co1$action, fixed = TRUE) && grepl("--key-type", co1$action, fixed = TRUE),
        paste("CO-01 blocks when under half of the IDs map to the OrgDb:", co1$evidence))
}
check(!file.exists(file.path(suite, "Rplots.pdf")), "no Rplots.pdf")
if (length(fail)) quit(status = 1) else cat("SMOKE PASSED\n")
