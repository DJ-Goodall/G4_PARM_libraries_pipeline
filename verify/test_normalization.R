#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# verify/test_normalization.R
#
# Assert that the normalisation implemented in scripts/03_normalize_activity.R is
# the one vansteensellab/PARM_preprocessing_pipeline scripts/normalize_counts.py
# performs, and that the column contract holds on the real deposit.
#
# The fixture is nine REAL rows of the MH4 count table (the header rows), not
# synthetic numbers, so the test exercises the actual column semantics.
#
#   1. RPM is per-column, i.e. col / sum(col) * 1e6.
#   2. The AUTO pseudocount is the 0.1 quantile of that replicate's NON-ZERO
#      ratios — not of all ratios, and not a global constant.
#   3. Activity is the mean over replicates of log2(ratio), not log2 of the mean.
#   4. pDNA_MH04_T1 + pDNA_MH04_T2 == pDNA_T1_T2_sum on the real file. A cheap
#      structural check that the configured columns are the intended ones.
#   5. The >= 10 threshold is usable on the pDNA sum and NOT on iPCR. This is the
#      evidence behind the choice of denominator, so it is asserted rather than
#      argued: see docs/decisions/normalization-denominator.md.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table) })
source(file.path("scripts", "_shared", "helpers.R"))

pass <- 0L; fail <- 0L
ok <- function(cond, label) {
  if (isTRUE(cond)) { cat("[PASS] ", label, "\n", sep = ""); pass <<- pass + 1L }
  else { cat("[FAIL] ", label, "\n", sep = ""); fail <<- fail + 1L }
}

# --- Fixture: real rows from the deposit ----------------------------------
fx <- data.table::fread(text = paste(
  "iPCR\tpDNA_MH04_T1\tpDNA_MH04_T2\tpDNA_T1_T2_sum\tK562_B1\tK562_B2",
  "1\t73\t61\t134\t145\t149",
  "1\t11\t10\t21\t1\t0",
  "7\t27\t34\t61\t11\t1",
  "3\t37\t49\t86\t39\t7",
  "1\t10\t18\t28\t2\t4",
  "5\t33\t29\t62\t11\t11",
  "15\t70\t73\t143\t11\t16",
  "6\t64\t76\t140\t14\t39",
  "3\t44\t50\t94\t3\t2", sep = "\n"))

# --- 1. RPM ---------------------------------------------------------------
x <- fx$K562_B1
ok(isTRUE(all.equal(rpm(x), x / sum(x) * 1e6)),
   "rpm() is col / sum(col) * 1e6")
ok(isTRUE(all.equal(sum(rpm(x)), 1e6)),
   "rpm() sums to exactly 1e6")

# --- 2. AUTO pseudocount -------------------------------------------------
ratio <- rpm(fx$K562_B1) / rpm(fx$pDNA_T1_T2_sum)
nz <- ratio[is.finite(ratio) & ratio != 0]
ok(isTRUE(all.equal(auto_pseudocount(ratio, 0.1),
                    as.numeric(stats::quantile(nz, 0.1, names = FALSE)))),
   "the AUTO pseudocount is the 0.1 quantile of the NON-ZERO ratios")
ok(auto_pseudocount(ratio, 0.1) != as.numeric(stats::quantile(ratio, 0.1, names = FALSE)) ||
     !any(ratio == 0),
   "and it differs from the 0.1 quantile of ALL ratios whenever a zero is present (the distinction upstream makes)")

# --- 3. Activity is the mean of the logs ---------------------------------
fa <- fragment_activity(list(K562_B1 = fx$K562_B1, K562_B2 = fx$K562_B2),
                        fx$pDNA_T1_T2_sum, pseudocount = "AUTO", q = 0.1)
a1 <- normalize_replicate(fx$K562_B1, fx$pDNA_T1_T2_sum, "AUTO", 0.1)
a2 <- normalize_replicate(fx$K562_B2, fx$pDNA_T1_T2_sum, "AUTO", 0.1)
ok(isTRUE(all.equal(fa$activity, (a1 + a2) / 2)),
   "fragment activity is the MEAN over replicates of log2(ratio)")
mean_first <- log2(((rpm(fx$K562_B1) + rpm(fx$K562_B2)) / 2) / rpm(fx$pDNA_T1_T2_sum) +
                     fa$pseudocounts[[1]])
ok(!isTRUE(all.equal(fa$activity, mean_first)),
   "and is NOT log2 of the mean ratio, which would be a different statistic")
ok(length(fa$pseudocounts) == 2 && fa$pseudocounts[[1]] != fa$pseudocounts[[2]],
   "the pseudocount is computed per replicate, so the two replicates get different values")

# --- 4. The pDNA sum identity, on the real file --------------------------
cfg_path <- if (file.exists("config/config.effective.yaml")) "config/config.effective.yaml" else
  "config/config.yaml"
cfg <- load_config(cfg_path)
counts_file <- cfg$counts$file
if (file.exists(counts_file)) {
  hdr <- names(data.table::fread(counts_file, nrows = 0L))
  pc <- cfg$counts$pdna_columns; ps <- cfg$counts$pdna_sum_column
  real <- data.table::fread(counts_file, select = c(pc, ps), nrows = 200000L,
                            showProgress = FALSE)
  lhs <- rowSums(as.matrix(real[, ..pc])); rhs <- as.numeric(real[[ps]])
  ok(all(abs(lhs - rhs) < 1e-6),
     sprintf("%s == %s on the first %s rows of the real deposit",
             paste(pc, collapse = " + "), ps, format(nrow(real), big.mark = ",")))

  # --- 5. The threshold evidence ----------------------------------------
  inp <- data.table::fread(counts_file, select = c(cfg$counts$ipcr_column, ps),
                           nrows = 500000L, showProgress = FALSE)
  f_ipcr <- mean(inp[[cfg$counts$ipcr_column]] >= 10)
  f_pdna <- mean(inp[[ps]] >= 10)
  ok(f_pdna > 0.5 && f_ipcr < 0.5,
     sprintf("a >= 10 filter retains %.1f%% of fragments on %s but only %.1f%% on %s — the reason the denominator is the pDNA sum",
             100 * f_pdna, ps, 100 * f_ipcr, cfg$counts$ipcr_column))
  ok(identical(cfg$normalization$column, ps),
     sprintf("normalization.column is set to %s", ps))
} else {
  cat("[skip] the real count table is not present; the fixture checks above still ran\n")
}

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
