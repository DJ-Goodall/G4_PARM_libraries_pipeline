#!/usr/bin/env Rscript
# ============================================================================
# 28_negative_controls.R   (system R)   --- Stage H ---
#
# The nulls. An audit of the ancestor pipeline found, in essence, that "there is
# no null model in which a peak can fail to be called" — every analysis was built
# so that a positive result was the only possible output. The equivalent failure
# here would be a design in which a G4 association cannot fail to appear. These
# controls exist to make failure possible, and each one targets a SPECIFIC way this
# workflow could manufacture its own result.
#
#   1. STRAND-SWAP NULL. Randomly exchange each fragment's template and
#      non-template G4 counts, then recompute g4_class and re-run the strand
#      contrast. This destroys the strand assignment while preserving G4 presence,
#      motif count, GC, length, promoter and activity exactly. It targets rule 22:
#      if a "template vs non-template" difference survives here, it is an artefact
#      of the class construction and not of strand.
#      The swap is EXACT: flipping a fragment's cloned orientation is precisely an
#      exchange of those two counts, so the permuted data is a data set that the
#      library could genuinely have produced.
#
#   2. LABEL-PERMUTATION NULL. Permute activity WITHIN each promoter and re-run the
#      within-promoter G4 contrast. This targets rule 21's (1 | promoter_id) design
#      directly: it leaves every promoter's activity distribution untouched and
#      destroys only the fragment-to-activity correspondence. A surviving effect
#      would mean the design itself generates one.
#
#   3. C-RICH ARM. Fragments whose signed G4Hunter maximum is strongly NEGATIVE are
#      C-rich — G4 potential on the OPPOSITE strand, i-motif potential on this one.
#      They are as GC-rich as the G4 arm and are a directional comparison rather
#      than a permutation: an effect driven by GC composition appears in both arms
#      with the same sign, one driven by G-run structure does not.
#
#   4. SHUFFLED-PROMOTER NULL. Reassign each fragment's G4 status from a randomly
#      chosen OTHER promoter's fragment. Targets the possibility that the effect is
#      a promoter-level property leaking through the fragment-level design.
#
# HOW TO READ THE OUTPUT. Every null reports an observed statistic, the mean and SD
# of the permuted statistic, a z score and an empirical p. The observed effect
# should sit far outside the permuted distribution; the permuted mean should sit at
# zero. A permuted mean that is NOT near zero is the more serious finding of the
# two — it means the statistic is biased regardless of the data.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz   (rule 20)
# Outputs:  results/tables/negative_control_tests.csv
#           results/tables/negative_control_permutations.tsv.gz
#           results/figures/12_controls/{permutation_nulls,c_rich_arm}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/12_controls")
fig_root <- cfg$paths$figures %||% "results/figures"

ann_file <- tbl_path(cfg, "fragment_annotated.tsv.gz")
if (!file.exists(ann_file))
  stop("rule-20 output missing — run `annotate_fragments` first: ", ann_file)

nc     <- cfg$negative_controls
cells  <- cfg$cell_lines
n_perm <- as.integer(nc$n_permutations %||% 100L)
seed   <- as.integer(nc$seed %||% 2026L)
st     <- cfg$statistics
min_per_group <- as.integer(st$min_fragments_per_group %||% 3L)

message("[STEP 1] Reading")
ann <- data.table::fread(ann_file, showProgress = FALSE)
ann[, has_g4 := n_g4 > 0]
message("  ", format(nrow(ann), big.mark = ","), " fragment-promoter pairs; ",
        n_perm, " permutations at seed ", seed)

test_rows <- list(); perm_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

# One reporting shape for every null, so they cannot be summarised inconsistently.
summarise_null <- function(observed, permuted, control, cell_line, statistic, note) {
  permuted <- permuted[is.finite(permuted)]
  mu <- mean(permuted); sdv <- stats::sd(permuted)
  z <- if (is.finite(sdv) && sdv > 0) (observed - mu) / sdv else NA_real_
  # Two-sided empirical p with the +1 correction, so p is never exactly zero.
  emp_p <- (1 + sum(abs(permuted - mu) >= abs(observed - mu))) / (1 + length(permuted))
  add_row(control = control, cell_line = cell_line, statistic = statistic,
          n_permutations = length(permuted),
          observed = observed, permuted_mean = mu, permuted_sd = sdv,
          z_score = z, effect_size = observed - mu,
          effect_label = "observed minus permuted mean (log2 activity)",
          p_value = emp_p, note = note)
  perm_rows[[length(perm_rows) + 1L]] <<- data.frame(
    control = control, cell_line = cell_line, statistic = statistic,
    value = permuted, observed = observed, stringsAsFactors = FALSE)
  message(sprintf("  %-22s %-6s observed %+.4f  permuted %+.4f (SD %.4f)  z = %+.2f  p = %.4g",
                  control, cell_line, observed, mu, sdv, z, emp_p))
  # A biased statistic is worse news than a weak effect, and easy to miss.
  if (is.finite(sdv) && sdv > 0 && abs(mu) > 2 * sdv / sqrt(max(1, length(permuted))))
    warning(sprintf(paste0(
      "The %s null for %s centres on %+.5f rather than zero (permuted SD %.5f over %d ",
      "permutations). The statistic is biased under the null, so the observed value ",
      "must be read against this permuted mean and NOT against zero. Report the ",
      "difference, not the raw effect."), control, cell_line, mu, sdv, length(permuted)),
      call. = FALSE)
  invisible(NULL)
}

# The statistic every null is measured with: the median within-promoter difference
# in activity between two arms of fragments. Identical in form to rule 21's, so the
# observed value here and the effect size reported there are the same quantity.
#
# The input is always a data.table with exactly the columns `promoter_id`, `act`
# and `arm_flag`. Fixing the column names rather than passing them as strings is
# deliberate: every null below permutes one of those three, and a helper that could
# be pointed at a different column is a helper that can silently permute the wrong
# one.
within_promoter_delta <- function(d) {
  x <- d[, .(n_a = sum(arm_flag), n_b = sum(!arm_flag),
             m_a = mean(act[arm_flag]), m_b = mean(act[!arm_flag])),
         by = promoter_id]
  x <- x[n_a >= min_per_group & n_b >= min_per_group]
  if (!nrow(x)) return(NA_real_)
  stats::median(x$m_a - x$m_b, na.rm = TRUE)
}

# --- 1. Strand-swap null ---------------------------------------------------
if (isTRUE(nc$strand_swap %||% TRUE)) {
  message("[STEP 2] Strand-swap null")
  for (cl in cells) {
    acol <- paste0("activity_", cl)
    if (!acol %in% names(ann)) next
    d <- ann[is.finite(get(acol)) & has_g4,
             .(promoter_id, act = get(acol),
               nt = n_g4_template_reporter, nn = n_g4_nontemplate_reporter)]
    # Only fragments whose G4s are all on one strand carry a strand contrast.
    d <- d[(nt > 0 & nn == 0) | (nt == 0 & nn > 0)]
    if (nrow(d) < 100) { message("  ", cl, ": too few single-strand fragments"); next }
    d[, arm_flag := nn > 0]   # TRUE = non-template
    obs <- within_promoter_delta(d[, .(promoter_id, act, arm_flag)])

    set.seed(seed)
    perm <- vapply(seq_len(n_perm), function(i) {
      dd <- data.table::copy(d)
      flip <- stats::runif(nrow(dd)) < 0.5           # flipping the clone = swapping the counts
      dd[, arm_flag := data.table::fifelse(flip, !arm_flag, arm_flag)]
      within_promoter_delta(dd[, .(promoter_id, act, arm_flag)])
    }, numeric(1))
    summarise_null(obs, perm, "strand_swap", cl,
                   "median within-promoter (non-template minus template) activity",
                   "G4 presence, count, GC, length and activity are all preserved; only the strand label moves")
  }
}

# --- 2. Label-permutation null --------------------------------------------
if (isTRUE(nc$label_permutation %||% TRUE)) {
  message("[STEP 3] Label-permutation null")
  for (cl in cells) {
    acol <- paste0("activity_", cl)
    if (!acol %in% names(ann)) next
    d <- ann[is.finite(get(acol)), .(promoter_id, act = get(acol), arm_flag = has_g4)]
    if (nrow(d) < 100) next
    obs <- within_promoter_delta(d)

    set.seed(seed + 1L)
    perm <- vapply(seq_len(n_perm), function(i) {
      dd <- data.table::copy(d)
      dd[, act := act[sample(.N)], by = promoter_id]   # within promoter only
      within_promoter_delta(dd)
    }, numeric(1))
    summarise_null(obs, perm, "label_permutation", cl,
                   "median within-promoter (G4 minus no G4) activity",
                   "activity permuted within each promoter; each promoter's own distribution is untouched")
  }
}

# --- 3. Shuffled-promoter null --------------------------------------------
message("[STEP 4] Shuffled-promoter null")
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol)), .(promoter_id, act = get(acol), arm_flag = has_g4)]
  if (nrow(d) < 100) next
  obs <- within_promoter_delta(d)
  set.seed(seed + 2L)
  perm <- vapply(seq_len(n_perm), function(i) {
    dd <- data.table::copy(d)
    dd[, arm_flag := sample(arm_flag)]                 # across promoters, not within
    within_promoter_delta(dd)
  }, numeric(1))
  summarise_null(obs, perm, "shuffled_g4_status", cl,
                 "median within-promoter (G4 minus no G4) activity",
                 "G4 status shuffled across the whole library, breaking the promoter-level structure too")
}

# --- 4. C-rich arm ---------------------------------------------------------
# Not a permutation: a real, GC-matched-by-construction comparison group.
if (isTRUE(nc$c_rich_arm %||% TRUE) && "g4h_max" %in% names(ann)) {
  message("[STEP 5] C-rich arm")
  for (cl in cells) {
    acol <- paste0("activity_", cl)
    if (!acol %in% names(ann)) next
    d <- ann[is.finite(get(acol)) & is.finite(g4h_max)]
    thr <- stats::quantile(abs(d$g4h_max), 0.9, na.rm = TRUE)
    g_rich <- d[g4h_max >= thr, get(acol)]
    c_rich <- d[g4h_max <= -thr, get(acol)]
    neutral <- d[abs(g4h_max) < stats::quantile(abs(d$g4h_max), 0.5, na.rm = TRUE), get(acol)]
    if (length(g_rich) < 100 || length(c_rich) < 100) {
      message("  ", cl, ": too few fragments in one arm; skipped"); next
    }
    for (pair in list(list("g_rich_vs_neutral", g_rich, neutral),
                      list("c_rich_vs_neutral", c_rich, neutral),
                      list("g_rich_vs_c_rich", g_rich, c_rich))) {
      w <- safe_test(stats::wilcox.test(pair[[2]], pair[[3]]), NULL)
      add_row(control = "c_rich_arm", cell_line = cl, statistic = pair[[1]],
              n_permutations = NA_integer_,
              observed = mean(pair[[2]]) - mean(pair[[3]]),
              permuted_mean = NA_real_, permuted_sd = NA_real_, z_score = NA_real_,
              effect_size = cohens_d(pair[[2]], pair[[3]]),
              effect_label = "Cohen's d between the two arms",
              p_value = if (is.null(w)) NA_real_ else w$p.value,
              note = sprintf("|G4Hunter| >= %.3f defines the extreme arms; C-rich is as GC-rich as G-rich, so a GC-driven effect appears in both with the SAME sign", thr))
    }
    message(sprintf("  %-6s G-rich vs C-rich mean difference %+.4f log2 (n = %s vs %s)",
                    cl, mean(g_rich) - mean(c_rich),
                    format(length(g_rich), big.mark = ","),
                    format(length(c_rich), big.mark = ",")))
  }
}

# --- 5. Tables -------------------------------------------------------------
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "negative_control_tests.csv"))
perms <- dplyr::bind_rows(perm_rows)
data.table::fwrite(perms, tbl_path(cfg, "negative_control_permutations.tsv.gz"), sep = "\t")

# The gate that matters: a null that reproduces the observed effect means the
# design manufactures it.
fails <- tests[is.finite(tests$z_score) & abs(tests$z_score) < 2 &
                 tests$control %in% c("label_permutation", "shuffled_g4_status"), ]
if (nrow(fails))
  warning(sprintf(paste0(
    "The observed effect lies WITHIN 2 SD of the permuted null for %d control/cell ",
    "combination(s): %s. For those, the within-promoter G4 effect is not ",
    "distinguishable from what the design produces on permuted data, and it must not ",
    "be reported as a finding. This is the intended function of these controls, not a ",
    "malfunction."), nrow(fails),
    paste(sprintf("%s/%s", fails$control, fails$cell_line), collapse = ", ")),
    call. = FALSE)

# --- 6. Figures ------------------------------------------------------------
message("[STEP 6] Figures")
if (nrow(perms)) {
  perms$cell_line <- factor(perms$cell_line, levels = cells)
  obs_dt <- unique(perms[, c("control", "cell_line", "observed")])
  p_n <- ggplot(perms, aes(x = value)) +
    geom_histogram(bins = 30, fill = "grey72", colour = "white") +
    geom_vline(data = obs_dt, aes(xintercept = observed), colour = "#D95F02",
               linewidth = 0.9) +
    facet_grid(control ~ cell_line, scales = "free") +
    labs(title = "Permutation nulls",
         subtitle = paste0("Grey = the statistic on ", n_perm,
                           " permuted datasets; orange = the observed value. The observed ",
                           "line should sit clearly outside the grey distribution, and the ",
                           "grey distribution should be centred on zero — a null centred ",
                           "elsewhere means the statistic itself is biased"),
         x = "Median within-promoter activity difference (log2)", y = "Permutations") +
    theme_pub()
  save_plot(p_n, "permutation_nulls", "12_controls", fig_root, width = 11, height = 7)
}

cr <- tests[tests$control == "c_rich_arm", ]
if (nrow(cr)) {
  cr$cell_line <- factor(cr$cell_line, levels = cells)
  cr$statistic <- factor(cr$statistic,
                         levels = c("g_rich_vs_neutral", "c_rich_vs_neutral", "g_rich_vs_c_rich"),
                         labels = c("G-rich vs neutral", "C-rich vs neutral",
                                    "G-rich vs C-rich"))
  p_c <- ggplot(cr, aes(x = statistic, y = observed, fill = cell_line)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    scale_fill_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL,
                      drop = FALSE) +
    labs(title = "The C-rich arm: composition or structure?",
         subtitle = paste0("C-rich fragments are as GC-rich as G-rich ones but cannot form a ",
                           "G4 on the analysed strand. If the first two bars point the SAME ",
                           "way the effect tracks GC content; if they point opposite ways it ",
                           "tracks G-run structure"),
         x = NULL, y = "Mean activity difference (log2)") +
    theme_pub()
  save_plot(p_c, "c_rich_arm", "12_controls", fig_root, width = 10, height = 5)
}

message("\n28_negative_controls.R done.")
