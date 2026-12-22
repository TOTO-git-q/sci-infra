#!/usr/bin/env Rscript
# Synthetic optional tables: retain the original decision interval and fail
# the narrow declared-decision exception without inventing a scientific interval.
a <- commandArgs(FALSE)
me <- sub("^--file=", "", a[grep("^--file=", a)][1L])
runner <- normalizePath(file.path(dirname(me), "..", "scripts", "run_assoc.R"))
rscript <- Sys.getenv("MEDSTAT_TEST_RSCRIPT", file.path(R.home("bin"), "Rscript"))
out <- Sys.getenv("MEDSTAT_ASSOC_CONTENT_TEST_OUTPUT", tempfile("assoc-content-"))
stopifnot(!dir.exists(out)); dir.create(out, recursive=TRUE)
set.seed(425)
d <- data.frame(trt=rep(0:1, 240), age=stats::runif(480, 35, 75))
d$score <- .08*d$trt + .02*d$age + stats::rnorm(480, sd=.6)
data <- file.path(out, "synthetic.csv")
utils::write.csv(d, data, row.names=FALSE)
d <- utils::read.csv(data)
meta <- list(trt=list(label="Assigned treatment", unit="", scale=1),
             age=list(label="Age", unit="years", scale=1),
             score=list(label="Outcome score", unit="score units", scale=1))
meta_path <- file.path(out, "var-meta.json")
jsonlite::write_json(meta, meta_path, auto_unbox=TRUE)
fit <- stats::lm(score ~ trt + age, data=d)
estimate <- unname(stats::coef(fit)["trt"])
se <- summary(fit)$coefficients["trt", "Std. Error"]
ci <- estimate + c(-1,1)*stats::qt(.95, stats::df.residual(fit))*se
roundtrip <- function(x) {
  p <- file.path(out, "expected.csv")
  utils::write.csv(data.frame(value=x),p,row.names=FALSE)
  utils::read.csv(p)$value
}
n <- 0L
check <- function(ok, label) {
  stopifnot(isTRUE(ok)); n <<- n+1L; cat("PASS:",label,"\n")
}
for (framing in c("ni", "equivalence")) {
  dest <- file.path(out, framing)
  margin <- if (framing=="ni") c("--ni-margin", ".5", "--ni-direction", "higher-is-worse") else c("--equivalence-margin", ".5")
  args <- c(runner, "--data", data, "--exposure", "trt", "--outcome", "score",
    "--model", "linear", "--model3", "age", "--model3-rationale", "Prespecified age adjustment",
    "--design", "cohort", margin, "--margin-rationale", "Synthetic fixture margin",
    "--labels", "trt=Assigned treatment;age=Age;score=Outcome score", "--var-meta", meta_path,
    "--prefix", "optional", "--outdir", dest)
  log <- suppressWarnings(system2(rscript, shQuote(args), stdout=TRUE, stderr=TRUE))
  writeLines(log, file.path(out,paste0(framing,".log")))
  check(is.null(attr(log,"status")),paste(framing,"real CLI exits zero"))
  tab <- utils::read.csv(file.path(dest,"tables","optional_ni.csv"))
  check(identical(tab$estimate,roundtrip(estimate)),paste(framing,"estimate equals independent lm exactly"))
  check(identical(c(tab$ci_low,tab$ci_high),roundtrip(ci)),paste(framing,"original 90% interval equals independent t interval exactly"))
  check(identical(tab$ci_level,.9),paste(framing,"keeps declared confidence level"))
  text <- paste(readLines(file.path(dest,"tables","optional_ni.md")),collapse=" ")
  check(grepl("90% CI",text,fixed=TRUE) && grepl(tab$verdict,text,fixed=TRUE),paste(framing,"reader retains actual level and verdict"))
  report <- jsonlite::fromJSON(file.path(dest,"qc","content_gate.json"),simplifyVector=FALSE)
  rows <- Filter(function(x) x$path=="tables/optional_ni.md",report$artifacts)
  stopifnot(length(rows)==1L)
  blocked <- names(Filter(function(x) identical(x$status,"blocked"),rows[[1]]$checks))
  check(length(blocked)==0L,paste(framing,"source-bound 90% decision exception passes the fully labeled table"))
  check(grepl("alpha = 0.05",text,fixed=TRUE) && grepl("margin = 0.5",text,fixed=TRUE),paste(framing,"footnote states alpha and original margin"))
  check(if(framing=="ni") grepl("only one one-sided test is performed",text,fixed=TRUE) && !grepl("two one-sided tests",text,fixed=TRUE) else grepl("two one-sided tests",text,fixed=TRUE),paste(framing,"footnote describes the actual number of one-sided tests"))
  check(rows[[1]]$checks[["FT-T07"]]$status=="pass",paste(framing,"display cells bind exactly to source"))
}
read_model <- function(f) readBin(file.path(out,f,"tables","optional_model_progression.csv"),"raw",1e7)
check(identical(read_model("ni"),read_model("equivalence")),"framing leaves all main model CSV bytes identical")
cat(sprintf("PASS %d / FAIL 0\n",n))
