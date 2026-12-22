#!/usr/bin/env Rscript
# recur_testdata.R -- fixtures for the recurrent-events smoke test.
#
# Everything here is written from installed package data, so the fixtures carry
# published, checkable numbers rather than a private simulation:
#   bladder2    survival's Andersen-Gill (long) layout of the bladder tumour
#               trial -- the dataset PACK C-1a/C-1c are stated on
#   bladder     the same trial in the Wei-Lin-Weissfeld (wide) layout -- C-1b
#   readmission frailtypack's colorectal readmission cohort, which carries a
#               terminal event (death) and is what the joint frailty anchors use
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

re_write_fixtures <- function(dir) {
  suppressPackageStartupMessages(library(survival))
  out <- list()

  b2 <- as.data.frame(survival::bladder2)
  b2$arm <- ifelse(b2$rx == 1, "placebo", "thiotepa")
  out$bladder_long <- file.path(dir, "bladder_long.csv")
  utils::write.csv(b2, out$bladder_long, row.names = FALSE)

  bl <- as.data.frame(survival::bladder)
  bl$arm <- ifelse(bl$rx == 1, "placebo", "thiotepa")
  out$bladder_wide <- file.path(dir, "bladder_wide.csv")
  utils::write.csv(bl, out$bladder_wide, row.names = FALSE)

  # bladder2 with a trailing censored interval of 10 months added to every
  # subject. bladder is the ONE dataset on which a by-event-order table happens
  # to be lossless -- nobody in it is observed past their 4th recurrence -- which
  # is why the module's own by-order reshape could refuse itself on ordinary data
  # for a whole review round without the smoke test noticing. This fixture is
  # bladder2 with that coincidence removed: total follow-up 2480 + 10 * 85 =
  # 3330, and the 14 subjects with 4 events now have observation beyond their
  # 4th.
  tails <- do.call(rbind, lapply(split(seq_len(nrow(b2)), as.character(b2$id)), function(i) {
    r <- b2[i[which.max(b2$stop[i])], , drop = FALSE]
    r$start <- max(b2$stop[i]); r$stop <- max(b2$stop[i]) + 10; r$event <- 0
    r$enum <- max(b2$enum[i]) + 1
    r
  }))
  bt <- rbind(b2, tails)
  bt <- bt[order(bt$id, bt$start), ]
  out$bladder_tail <- file.path(dir, "bladder_tail.csv")
  utils::write.csv(bt, out$bladder_tail, row.names = FALSE)

  # per-subject counts, for the count data shape
  sp <- split(seq_len(nrow(b2)), as.character(b2$id))
  cnt <- do.call(rbind, lapply(sp, function(i) {
    data.frame(id = b2$id[i[1]], arm = b2$arm[i[1]], size = b2$size[i[1]],
               number = b2$number[i[1]],
               n_events = sum(b2$event[i]),
               followup = max(b2$stop[i]) - min(b2$start[i]),
               stringsAsFactors = FALSE)
  }))
  out$bladder_count <- file.path(dir, "bladder_count.csv")
  utils::write.csv(cnt, out$bladder_count, row.names = FALSE)

  if (requireNamespace("frailtypack", quietly = TRUE)) {
    e <- new.env()
    utils::data("readmission", package = "frailtypack", envir = e)
    rd <- as.data.frame(e$readmission)
    rd$chemo <- as.character(rd$chemo)
    rd$sex <- as.character(rd$sex)
    rd$dukes <- as.character(rd$dukes)
    out$readmission <- file.path(dir, "readmission.csv")
    utils::write.csv(rd, out$readmission, row.names = FALSE)
  }
  out
}

RE_LBL_BLADDER <- paste0(
  "arm=Treatment group;arm:placebo=Placebo;arm:thiotepa=Thiotepa;",
  "event=Bladder tumour recurrence;size=Initial tumour size;number=Initial tumour number")

RE_LBL_READMISSION <- paste0(
  "chemo=Chemotherapy;chemo:NonTreated=Not treated;chemo:Treated=Treated;",
  "event=Hospital readmission;death=Death;dukes=Dukes stage;sex=Sex")
