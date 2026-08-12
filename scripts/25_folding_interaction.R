#!/usr/bin/env Rscript
# ============================================================================
# 25_folding_interaction.R   (system R)   --- Stage F ---
#
# Does the activity effect concentrate in the motifs a folding model thinks will
# actually fold?
#
# THE LOGIC. pqsfinder answers "does this sequence match the G4 grammar". DeepG4
# answers, from sequence alone, "does this look like a window where a G4 forms".
# Those are different questions, and the difference is testable: if the activity
# effect is caused by G4 formation, it should be larger among motifs DeepG4 scores
# highly than among motifs it scores low. That INTERACTION is a much more specific
# prediction than the main effect, because a confound shared by all G4-containing
# fragments — GC content, a co-occurring transcription-factor site, promoter
# composition — is present in both strata and cancels out of the difference.
#
# WHAT THIS IS NOT. It is prediction, not observation. No experimental G4 map is
# used in v1, so nothing here can establish that a G4 folded at a fragment; it can
# only establish that the effect tracks a model's opinion about folding. Two
# consequences to state plainly wherever this rule's numbers appear:
#   * a positive interaction is suggestive of a folding-dependent mechanism, but
#     DeepG4 and pqsfinder are both sequence models and can share a bias;
#   * a null interaction is weak evidence against folding, because DeepG4's own
#     discrimination on this data is measured in rule 17 and may simply be too
#     coarse to separate the strata. Read deepg4_sanity_metrics.csv first.
#
# THE EPISOMAL CAVEAT STILL APPLIES, AND IT CUTS BOTH WAYS. The MPRA measures the
# fragment on a plasmid with different topology and chromatin from the native locus.
# A sequence that folds in the genome need not fold in the reporter, and vice versa.
#
# WHY NOT JUST READ RULE 23. Rule 23 regresses activity on the DeepG4 score as a
# continuous dose response. This rule asks a different question: within fragments
# that ALREADY contain a pqsfinder motif, does a high DeepG4 score add anything?
# The `has_g4 * supported` term is covariate-adjusted and within-promoter, which a
# marginal dose curve is not.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz   (rule 20)
#           results/tables/fragment_deepg4.tsv.gz      (rule 15)
# Outputs:  results/tables/folding_interaction_tests.csv
#           results/figures/04_folding/{effect_by_deepg4_stratum,
#             deepg4_interaction_estimates}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(lme4); library(lmerTest)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/04_folding")
fig_root <- cfg$paths$figures %||% "results/figures"

ann_file <- tbl_path(cfg, "fragment_annotated.tsv.gz")
dg_file  <- tbl_path(cfg, "fragment_deepg4.tsv.gz")
if (!file.exists(ann_file))
  stop("rule-20 output missing — run `annotate_fragments` first: ", ann_file)
# DeepG4 is now this rule's only substrate, so its absence is a structural failure
# rather than a degraded mode. An empty table here would look like a null result.
if (!file.exists(dg_file))
  stop("rule-15 output missing — run `deepg4_predict` first: ", dg_file, "\n",
       "  This rule has no other substrate: without DeepG4 probabilities there is no\n",
       "  folding stratum to interact with, and writing an empty table would be\n",
       "  indistinguishable from a null interaction.")

cells <- cfg$cell_lines
st    <- cfg$statistics
min_per_group <- as.integer(st$min_fragments_per_group %||% 3L)
max_frag <- st$max_lmm_fragments
seed  <- as.integer(st$lmm_seed %||% 42L)
p_thr <- as.numeric(cfg$deepg4$probability_threshold %||% 0.5)
norm_col <- cfg$normalization$column
ipcr_col <- cfg$counts$ipcr_column %||% "iPCR"

message("[STEP 1] Reading")
ann <- data.table::fread(ann_file, showProgress = FALSE)
dgt <- data.table::fread(dg_file, showProgress = FALSE)
if (!"deepg4_max_prob_pqs" %in% names(dgt))
  stop("fragment_deepg4.tsv.gz has no deepg4_max_prob_pqs column; rule 15 did not ",
       "produce the PQS arm.")
ann <- merge(ann, dgt[, .(fragment_id, deepg4_max_prob_pqs)], by = "fragment_id",
             all.x = TRUE)
ann[, has_g4 := n_g4 > 0]
message(sprintf("  %s pairs; %.2f%% of G4-containing pairs carry a DeepG4 probability",
                format(nrow(ann), big.mark = ","),
                100 * mean(is.finite(ann$deepg4_max_prob_pqs[ann$has_g4]))))

# If almost every motif lands on one side of the threshold there is no contrast to
# estimate, and the interaction will be an artefact of a handful of fragments.
g4_rows <- ann[has_g4 & is.finite(deepg4_max_prob_pqs)]
frac_high <- if (nrow(g4_rows)) mean(g4_rows$deepg4_max_prob_pqs >= p_thr) else NA_real_
message(sprintf("  %.2f%% of motif-bearing fragments are above the %.2f threshold",
                100 * frac_high, p_thr))
if (is.finite(frac_high) && (frac_high > 0.98 || frac_high < 0.02))
  warning(sprintf(paste0(
    "%.2f%% of motif-bearing fragments fall on one side of deepg4.probability_threshold ",
    "(%.2f), so the two folding strata are extremely unbalanced and the interaction ",
    "below is estimated from very few fragments in the small arm. Prefer the ",
    "quintile figure, which does not depend on a threshold, and consider whether a ",
    "threshold at this point is informative for this data at all."),
    100 * frac_high, p_thr), call. = FALSE)

test_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

# --- 1. The strata, descriptively ----------------------------------------
# The same within-promoter delta as rule 21, computed separately for motifs above
# and below the threshold. The DIFFERENCE of the two is the interaction.
message("[STEP 2] Within-promoter effect, split by predicted folding")
strat_rows <- list()
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol))]
  d[, centred := get(acol) - mean(get(acol), na.rm = TRUE), by = promoter_id]
  # `has_g4 == FALSE`, not `!has_g4`: data.table reads a leading `!` in i as not-join
  # syntax, strips it, and is left with a bare symbol it then looks for in the calling
  # scope -- an error, not a filter. The comparison also drops NA rather than keeping
  # it, which is what a G4-free reference stratum should do.
  ref <- d[has_g4 == FALSE, centred]
  if (!length(ref)) { message("  ", cl, ": no G4-free reference stratum"); next }

  for (arm in c("high", "low")) {
    idx <- if (arm == "high")
      d$has_g4 & is.finite(d$deepg4_max_prob_pqs) & d$deepg4_max_prob_pqs >= p_thr else
      d$has_g4 & is.finite(d$deepg4_max_prob_pqs) & d$deepg4_max_prob_pqs < p_thr
    x <- d$centred[idx]
    if (length(x) < min_per_group) {
      message(sprintf("  %-6s DeepG4 %-4s only %d fragments; not tested", cl, arm, length(x)))
      next
    }
    w <- safe_test(stats::wilcox.test(x, ref), NULL)
    eff <- mean(x) - mean(ref)
    add_row(test = "g4_effect_by_predicted_folding", cell_line = cl, arm = arm,
            n = length(x), n_reference = length(ref),
            effect_size = eff,
            effect_label = "within-promoter activity vs G4-free fragments (log2)",
            cohens_d = cohens_d(x, ref),
            p_value = if (is.null(w)) NA_real_ else w$p.value)
    strat_rows[[length(strat_rows) + 1L]] <- data.frame(
      cell_line = cl, arm = arm, n = length(x), effect = eff, stringsAsFactors = FALSE)
    message(sprintf("  %-6s DeepG4 %-4s n = %-8s delta = %+.4f log2",
                    cl, arm, format(length(x), big.mark = ","), eff))
  }
}

# --- 2. The interaction, as a model term ---------------------------------
# Adjusted for the same covariates as rule 21 so the two are directly comparable.
message("[STEP 3] The interaction term")
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol))]
  d[, supported := has_g4 & is.finite(deepg4_max_prob_pqs) &
      deepg4_max_prob_pqs >= p_thr]
  # Only promoters containing the contrast contribute to a within-promoter term.
  keep <- d[, .(v = length(unique(paste(has_g4, supported)))), by = promoter_id][v > 1,
                                                                                promoter_id]
  d <- d[promoter_id %in% keep]
  if (nrow(d) < 1000 || sum(d$supported) < min_per_group) {
    message("  ", cl, ": too little contrast for a model"); next
  }
  if (!is.null(max_frag) && !is.na(max_frag) && nrow(d) > as.numeric(max_frag)) {
    set.seed(seed)
    frac <- as.numeric(max_frag) / nrow(d)
    d <- d[, .SD[sample(.N, max(2L, ceiling(.N * frac)))], by = promoter_id]
  }
  d[, y := get(acol)]
  d[, log10_pdna := log10(get(norm_col) + 1)]
  d[, log10_ipcr := log10(get(ipcr_col) + 1)]
  fml <- y ~ has_g4 * supported + gc_content + fragment_length +
    log10_pdna + log10_ipcr + position_relative_to_tss + (1 | promoter_id)
  fit <- safe_test(lmerTest::lmer(fml, data = d,
                                  control = lme4::lmerControl(calc.derivs = FALSE)), NULL)
  if (is.null(fit)) {
    warning(sprintf("The interaction model failed to fit for %s; no row is reported.", cl),
            call. = FALSE)
    next
  }
  co <- as.data.frame(summary(fit)$coefficients)
  rn <- grep("has_g4TRUE:supportedTRUE", rownames(co), value = TRUE)
  if (!length(rn)) next
  ci <- safe_test(stats::confint(fit, method = "Wald", parm = rn[1]), NULL)
  add_row(test = "predicted_folding_interaction_lmm", cell_line = cl, arm = "interaction",
          n = nrow(d), n_reference = NA_integer_,
          effect_size = co[rn[1], "Estimate"],
          effect_label = sprintf("extra within-promoter activity of a motif with DeepG4 p >= %.2f over one below it (log2)", p_thr),
          cohens_d = NA_real_,
          conf_low = if (is.null(ci)) NA_real_ else ci[1, 1],
          conf_high = if (is.null(ci)) NA_real_ else ci[1, 2],
          icc_promoter = lmm_icc(fit),
          p_value = co[rn[1], ncol(co)])
  message(sprintf("  %-6s interaction beta = %+.4f log2 [%.4f, %.4f]  n = %s",
                  cl, co[rn[1], "Estimate"],
                  if (is.null(ci)) NA_real_ else ci[1, 1],
                  if (is.null(ci)) NA_real_ else ci[1, 2],
                  format(nrow(d), big.mark = ",")))
}

tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "folding_interaction_tests.csv"))
message("  wrote ", tbl_path(cfg, "folding_interaction_tests.csv"), " (", nrow(tests), " rows)")

# --- 3. Figures ------------------------------------------------------------
message("[STEP 4] Figures")

# The threshold-free view: quintiles of DeepG4 probability among fragments that
# already contain a motif. This is the figure to trust if the strata are unbalanced.
dd_list <- list()
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol)) & has_g4 & is.finite(deepg4_max_prob_pqs)]
  if (!nrow(d)) next
  d[, centred := get(acol) - mean(get(acol), na.rm = TRUE), by = promoter_id]
  brk <- unique(stats::quantile(d$deepg4_max_prob_pqs, seq(0, 1, 0.2), na.rm = TRUE))
  if (length(brk) < 3) next
  d[, q := cut(deepg4_max_prob_pqs, brk, include.lowest = TRUE, labels = FALSE)]
  dd_list[[cl]] <- d[, .(cell_line = cl, n = .N, mean_centred = mean(centred),
                         se = stats::sd(centred) / sqrt(.N),
                         mean_prob = mean(deepg4_max_prob_pqs)), by = q]
}
dd <- data.table::rbindlist(dd_list, fill = TRUE)
if (nrow(dd)) {
  dd$cell_line <- factor(dd$cell_line, levels = cells)
  p_q <- ggplot(dd, aes(x = mean_prob, y = mean_centred, colour = cell_line)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
    geom_errorbar(aes(ymin = mean_centred - 2 * se, ymax = mean_centred + 2 * se),
                  width = 0.01) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg),
                        name = NULL, drop = FALSE) +
    labs(title = "G4-containing fragments, by DeepG4 predicted folding probability",
         subtitle = paste0("Quintiles among fragments that ALREADY contain a pqsfinder ",
                           "motif, so this asks about predicted folding given a motif — ",
                           "not about motif presence. Error bars are 2 SE. Prediction, ",
                           "not observation: no experimental G4 map is used in v1"),
         x = "Mean DeepG4 probability in the quintile",
         y = "Within-promoter activity (log2)") +
    theme_pub()
  save_plot(p_q, "effect_by_deepg4_stratum", "04_folding", fig_root,
            width = 10, height = 5.5)
}

# The interaction estimates themselves, with intervals — the quantity to report.
it <- tests[tests$test == "predicted_folding_interaction_lmm" &
              is.finite(tests$effect_size), ]
if (nrow(it)) {
  it$cell_line <- factor(it$cell_line, levels = cells)
  p_i <- ggplot(it, aes(x = effect_size, y = cell_line, colour = cell_line)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
    geom_errorbar(aes(xmin = conf_low, xmax = conf_high), orientation = "y",
                  width = 0.2) +
    geom_point(size = 3) +
    scale_colour_manual(values = cell_palette(cfg), guide = "none", drop = FALSE) +
    labs(title = "Does a high DeepG4 score add activity on top of containing a motif?",
         subtitle = sprintf(paste0(
           "Within-promoter, covariate-adjusted interaction (DeepG4 p >= %.2f) with Wald ",
           "intervals. An interval overlapping zero in all three lines means predicted ",
           "folding adds nothing detectable beyond motif presence — read that beside ",
           "DeepG4's own AUROC in deepg4_sanity_metrics.csv before interpreting it"),
           p_thr),
         x = "Interaction estimate (log2 activity)", y = NULL) +
    theme_pub()
  save_plot(p_i, "deepg4_interaction_estimates", "04_folding", fig_root,
            width = 10, height = 4)
}

message("\n25_folding_interaction.R done.")
