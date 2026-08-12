#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# verify/test_promoter_geometry.R
#
# The regression test for the minus-strand class of bug. It exists because an
# earlier draft of 04_build_promoters.R placed the TSS with `end - downstream` on
# BOTH strands, which is the plus-strand formula. On the minus strand that put the
# TSS 200 bp from where it belongs, and every `position_relative_to_tss` value for
# half the promoters would have been wrong — silently, with no error and no
# implausible-looking output.
#
# The window is -upstream/+downstream in TRANSCRIPTION order, so in genomic
# coordinates:
#     + strand:  (TSS - up) .. (TSS + dn)   =>  TSS = start + up
#     - strand:  (TSS - dn) .. (TSS + up)   =>  TSS = end   - up
# The TSS always sits `up` bases in from the window's 5' END, and the 5' end is
# `start` on + and `end` on -.
#
# Checks:
#   1. The formula, on synthetic windows of both strands.
#   2. The plus-strand formula applied to a minus-strand window is WRONG by
#      (up - dn) bp — i.e. the bug is detectable, so this test has teeth.
#   3. On the real promoter table (if built): every window is exactly the expected
#      width, and the TSS is `up` from the 5' end on both strands.
#   4. position_relative_to_tss in the real fragment map is signed in transcription
#      order, so upstream is negative on both strands.
# ---------------------------------------------------------------------------

source(file.path("scripts", "_shared", "helpers.R"))

pass <- 0L; fail <- 0L
ok <- function(cond, label) {
  if (isTRUE(cond)) { cat("[PASS] ", label, "\n", sep = ""); pass <<- pass + 1L }
  else { cat("[FAIL] ", label, "\n", sep = ""); fail <<- fail + 1L }
}

cfg_path <- if (file.exists("config/config.effective.yaml")) "config/config.effective.yaml" else
  "config/config.yaml"
cfg <- load_config(cfg_path)
up <- as.integer(cfg$promoters$upstream %||% 300L)
dn <- as.integer(cfg$promoters$downstream %||% 100L)
expected_width <- up + dn + 1L
cat(sprintf("Window: -%d/+%d, expected width %d bp\n", up, dn, expected_width))

# --- 1. The formula on synthetic windows ---------------------------------
tss_true <- c(10000L, 10000L)
strand   <- c("+", "-")
# Build the windows the way the geometry demands.
start1 <- ifelse(strand == "+", tss_true - up, tss_true - dn)
end1   <- ifelse(strand == "+", tss_true + dn, tss_true + up)
ok(all(end1 - start1 + 1L == expected_width),
   sprintf("synthetic windows are %d bp on both strands", expected_width))

tss_derived <- ifelse(strand == "-", end1 - up, start1 + up)
ok(all(tss_derived == tss_true),
   "TSS = start + up on '+', TSS = end - up on '-' recovers the true TSS on both strands")

d5 <- ifelse(strand == "-", end1 - tss_derived, tss_derived - start1)
ok(all(d5 == up),
   sprintf("the TSS sits exactly %d bp in from the window's 5' end on both strands", up))

# --- 2. The bug is detectable -------------------------------------------
tss_buggy <- ifelse(strand == "-", end1 - dn, start1 + up)   # plus-strand form on both
err <- abs(tss_buggy - tss_true)
ok(err[1] == 0 && err[2] == (up - dn),
   sprintf("the plus-strand formula misplaces the minus-strand TSS by exactly %d bp, so this test has teeth",
           up - dn))

# --- 3. The real promoter table ----------------------------------------
prom_file <- file.path(cfg$paths$tables %||% "results/tables", "promoter_windows.tsv.gz")
if (file.exists(prom_file)) {
  suppressPackageStartupMessages(library(data.table))
  p <- data.table::fread(prom_file, showProgress = FALSE)
  cat(sprintf("Real promoter table: %s windows\n", format(nrow(p), big.mark = ",")))
  # `start` is 0-based BED in the written table; convert to 1-based.
  s1 <- p$start + 1L; e1 <- p$end
  ok(all(e1 - s1 + 1L == expected_width),
     sprintf("every real window is exactly %d bp", expected_width))
  d5r <- ifelse(p$strand == "-", e1 - p$tss_position, p$tss_position - s1)
  ok(all(d5r == up),
     sprintf("the TSS is %d bp from the 5' end in all %s real windows, on both strands",
             up, format(nrow(p), big.mark = ",")))
  ok(all(p$tss_position >= s1 & p$tss_position <= e1),
     "every TSS lies inside its own window")
  n_minus <- sum(p$strand == "-")
  ok(n_minus > 0 && n_minus < nrow(p),
     sprintf("both strands are represented (%s minus of %s), so the minus-strand check is not vacuous",
             format(n_minus, big.mark = ","), format(nrow(p), big.mark = ",")))
} else {
  cat("[skip] results/tables/promoter_windows.tsv.gz not built yet; synthetic checks above still ran\n")
}

# --- 4. Signed position in the real fragment map -----------------------
map_file <- file.path(cfg$paths$tables %||% "results/tables", "fragment_promoter_map.tsv.gz")
if (file.exists(map_file)) {
  suppressPackageStartupMessages(library(data.table))
  m <- data.table::fread(map_file, showProgress = FALSE, nrows = 500000L)
  # Recompute independently and compare.
  expect <- ifelse(m$promoter_strand == "-",
                   m$tss_position - (m$start + m$end) / 2,
                   (m$start + m$end) / 2 - m$tss_position)
  ok(all(abs(expect - m$position_relative_to_tss) < 1e-6),
     "position_relative_to_tss is signed in transcription order on both strands")
  # And the sign is doing work: the distribution must not be identical between
  # strands' raw genomic offsets, or the flip was a no-op.
  raw_off <- (m$start + m$end) / 2 - m$tss_position
  minus <- m$promoter_strand == "-"
  ok(any(minus) &&
       !isTRUE(all.equal(stats::median(raw_off[minus]),
                         stats::median(m$position_relative_to_tss[minus]))),
     "the minus-strand sign flip changes the values, i.e. it is not a no-op")
} else {
  cat("[skip] results/tables/fragment_promoter_map.tsv.gz not built yet\n")
}

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
