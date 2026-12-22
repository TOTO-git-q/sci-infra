# make_module_lock.R -- lock 6 of ENGINEERING_PLAN (3.6): write
# skills/<module>/module_lock.json (schema omicstat.module_lock.v2). ASCII only.
#   Rscript tools/make_module_lock.R <module> [--check]
# --check recomputes every hash and exits 1 when a BLOCKING part of the
# committed lock differs (used by tools/run_tests.sh and the smoke tests);
# documentation drift is reported but never fails the check.
# Contents (same classification as mcp/module_seal.py):
#   code_hashes     every module script, calls registry, golden manifest
#   doc_hashes      SKILL.md, references/*.md, PACK.md, tests/ harness (advisory)
#   shared_runtime  sha256 over "<sha256>  <relpath>\n" lines of
#                   skills/_shared/scripts/**/*.R sorted by path (C order)
#   image_digest    image ID of the sealing container (environment$image)
#   packages, environment: as before
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript tools/make_module_lock.R <module> [--check]", call. = FALSE)
module <- args[1]; check_only <- "--check" %in% args
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- dirname(here)
source(file.path(root, "skills", "_shared", "scripts", "module_kit.R"))
mdir <- file.path(root, "skills", module)
if (!dir.exists(mdir)) stop(sprintf("OS_INVALID_PARAMETER: no module directory %s", mdir), call. = FALSE)
sha <- function(p) digest::digest(file = p, algo = "sha256")
rel <- function(p) substring(normalizePath(p, winslash = "/"), nchar(normalizePath(root, winslash = "/")) + 2)
is_doc <- function(r) grepl("[.]md$", r, ignore.case = TRUE) | grepl("^(tools|env)/", r) |
  (grepl("^skills/[^/]+/tests/", r) & !grepl("/tests/golden_manifest[.]csv$", r))
scripts <- sort(list.files(file.path(mdir, "scripts"), pattern = "[.]R$", full.names = TRUE), method = "radix")
core <- grep("_core[.]R$", scripts, value = TRUE)
ver <- NA_character_
for (f in core) {
  m <- regmatches(readLines(f), regexpr("^[A-Z0-9_]+_MODULE_VERSION <- \"[0-9.]+\"", readLines(f)))
  if (length(m)) ver <- sub(".*\"([0-9.]+)\"", "\\1", m[1])
}
# Modules created from module.json (no <PREFIX>_MODULE_VERSION constant) take the declared module version.
if (is.na(ver) && file.exists(file.path(mdir, "module.json"))) {
  mj <- jsonlite::fromJSON(file.path(mdir, "module.json"), simplifyVector = FALSE)$version
  if (is.character(mj) && length(mj) == 1L && grepl("^[0-9.]+$", mj)) ver <- mj
}
if (is.na(ver)) stop("OS_MISSING_PARAMETER: no <PREFIX>_MODULE_VERSION constant in the core script and no module.json version", call. = FALSE)
reg_path <- file.path(mdir, "scripts", "calls_registry.json")
reg <- jsonlite::fromJSON(reg_path, simplifyVector = FALSE)
pack <- file.path(root, "acceptance", "exemplars", module, "PACK.md")
files <- c(scripts, reg_path, file.path(mdir, "SKILL.md"), sort(list.files(file.path(mdir, "references"), recursive = TRUE, full.names = TRUE), method = "radix"),
           sort(list.files(file.path(mdir, "tests"), pattern = "[.]R$", recursive = TRUE, full.names = TRUE), method = "radix"),
           file.path(mdir, "tests", "golden_manifest.csv"), if (file.exists(pack)) pack)
hashes <- stats::setNames(lapply(files, sha), vapply(files, rel, ""))
doc <- is_doc(names(hashes))
shared <- sort(list.files(file.path(root, "skills", "_shared", "scripts"), pattern = "[.]R$", recursive = TRUE, full.names = TRUE), method = "radix")
shared_rel <- vapply(shared, rel, "")
ord <- order(shared_rel, method = "radix")
lines <- sprintf("%s  %s\n", vapply(shared[ord], sha, ""), shared_rel[ord])
env <- c(os_env_signature()[c("tier", "r", "bioconductor", "platform", "image")],
         list(env_version = jsonlite::fromJSON(file.path(root, "env", "r-env.json"))$env_version))
lock <- list(schema = "omicstat.module_lock.v2", module = module, module_version = ver,
             code_hashes = hashes[!doc], doc_hashes = hashes[doc],
             shared_runtime = list(lane = "R", fingerprint = digest::digest(paste(lines, collapse = ""), algo = "sha256", serialize = FALSE),
                                   files = length(lines)),
             image_digest = env$image,
             packages = lapply(reg$package_versions, function(x) NULL),
             environment = env)
for (p in names(reg$package_versions)) lock$packages[[p]] <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
out <- file.path(mdir, "module_lock.json")
txt <- jsonlite::toJSON(lock, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
if (check_only) {
  if (!file.exists(out)) { cat("FAIL: no module_lock.json\n"); quit(status = 1) }
  old <- jsonlite::fromJSON(out, simplifyVector = FALSE)
  same_map <- function(a, b) identical(sort(names(a)), sort(names(b))) && all(vapply(names(b), function(k) identical(a[[k]], b[[k]]), logical(1)))
  diff <- character()
  if (!identical(old$schema, lock$schema)) diff <- c(diff, "schema")
  if (!same_map(old$code_hashes, lock$code_hashes)) diff <- c(diff, "code_hashes")
  if (!identical(old$shared_runtime$fingerprint, lock$shared_runtime$fingerprint)) diff <- c(diff, "shared_runtime")
  if (!identical(old$image_digest, lock$image_digest)) diff <- c(diff, "image_digest")
  if (!same_map(old$environment, lock$environment)) diff <- c(diff, "environment")
  if (!same_map(old$packages, lock$packages)) diff <- c(diff, "packages")
  if (!identical(old$module_version, ver)) diff <- c(diff, "module_version")
  if (!same_map(old$doc_hashes, lock$doc_hashes)) cat("module_lock", module, ": advisory documentation drift (not blocking)\n")
  if (length(diff)) { cat("FAIL: module_lock.json is stale for:", paste(diff, collapse = ", "), "\n"); quit(status = 1) }
  cat(sprintf("module_lock %s %s: OK (%d code files)\n", module, ver, sum(!doc)))
} else {
  os_write_text(txt, out)
  cat(sprintf("wrote %s (%s, %d code + %d doc files, tier %s)\n", rel(out), ver, sum(!doc), sum(doc), lock$environment$tier))
}
