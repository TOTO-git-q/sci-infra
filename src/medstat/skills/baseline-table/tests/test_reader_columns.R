#!/usr/bin/env Rscript
# Synthetic display-only regression; no model fitting or patient data.
a <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", a[grep("^--file=", a)])
here <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(here, "../../_shared/scripts/render_md.R"))
source(file.path(here, "../scripts/baseline_table.R"))

fixture <- function(survey = FALSE, collision = TRUE, rct = FALSE) {
  gl <- c(if (collision) "Overall" else "Control", "Treated")
  list(table_body = data.frame(variable = c("age", "age"), label = c("Age", "Missing"),
         row_type = c("label", "missing"), stat_0 = c("50 (10)", "2"),
         stat_1 = c("40 (8)", "1"), stat_2 = c("60 (9)", "1"),
         p.value = c(.023, NA), q.value = c(.046, NA)),
       group_labels = gl, n_unweighted = stats::setNames(c(10L, 10L, 20L), c(gl, "Overall")),
       meta = list(survey = survey, smd = TRUE, do_test = !rct, p_adjust_method = "BH"),
       smd = list(average = c(age = .12)),
       trend = list(p = c(age = .04), failed = character()))
}
for (survey in c(FALSE, TRUE)) for (collision in c(FALSE, TRUE)) for (rct in c(FALSE, TRUE)) {
  bt <- fixture(survey, collision, rct)
  disp <- table1_to_display(bt, style = "ama")
  columns <- attr(disp, "reader_columns")
  expected <- c("reader_label", if (!collision || survey) "overall",
                paste0("grp_", bt$group_labels), "smd",
                if (!rct) c("p_value", "p_adjusted"), "p_trend")
  stopifnot(identical(columns, expected), length(columns) == ncol(disp), !anyNA(columns))
  # The surviving colliding column is bound to the group, never the total.
  stopifnot(!collision || identical(disp[[match("grp_Overall", columns)]], bt$table_body$stat_1))
  layout <- as.list(stats::setNames(names(disp), columns))
  stopifnot(identical(names(layout), columns), identical(unname(unlist(layout)), names(disp)))
  if ("overall" %in% columns) {
    # Renaming a display header must preserve its positional source binding.
    names(disp)[match("overall", columns)] <- "Overall (all participants, N = 20)"
    stopifnot(identical(attr(disp, "reader_columns"), columns))
    layout <- as.list(stats::setNames(names(disp), columns))
    stopifnot(identical(layout$overall, "Overall (all participants, N = 20)"))
  }
}
cat("Table 1 reader column regressions passed\n")
