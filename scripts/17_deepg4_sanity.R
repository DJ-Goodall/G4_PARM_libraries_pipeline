#!/usr/bin/env Rscript
# ============================================================================
# 17_deepg4_sanity.R   (system R)   --- Stage D ---
#
# Does DeepG4 actually discriminate on THIS data, in THIS genome? Before any
# DeepG4 score is allowed into a model in Stage F, it has to separate the
# sequences pqsfinder calls from random genomic background.
#
# TWO AUROCs, READ TOGETHER, NEVER SEPARATELY:
#   unmatched  PQS windows vs random genomic windows. Inflated by GC: G4 motifs
#              are GC-rich and so is anything that predicts them.
#   matched    PQS windows vs GC-matched windows. The honest number, but an
#              over-aggressive match can remove the signal being tested.
# A large drop from unmatched to matched says the predictor is mostly a GC
# detector. A small drop says it is finding structure beyond composition. A
# sibling pipeline reported the matched value alone (0.591) and could not tell
# those apart; that is the whole reason rule 11 builds both arms.
#
# This is a SOFT gate. A weak AUROC does not stop the workflow — it demotes
# DeepG4 to a ranking covariate and puts the number in the figure subtitle where
# a reader cannot miss it. pqsfinder and G4Hunter carry the primary calls
# regardless.
#
# AUROC here is the Mann-Whitney U statistic computed from ranks — exact, no
# thresholding, no extra dependency, and identical to the trapezoid area.
#
# Inputs:   results/tables/deepg4_pqs.tsv.gz    (rule 15)
#           cache/deepg4_background.rds         (rule 15)
#           results/tables/g4sp_topology.csv    (rule 16, optional)
# Outputs:  results/tables/deepg4_sanity_metrics.csv
#           results/tables/deepg4_sanity_tests.csv
#           results/figures/04_folding/{deepg4_auroc,deepg4_by_pqs_score,
#             deepg4_by_topology}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/04_folding")
fig_root <- cfg$paths$figures %||% "results/figures"

pqs_f <- tbl_path(cfg, "deepg4_pqs.tsv.gz")
bg_f  <- cache_path(cfg, "deepg4_background.rds")
min_auroc <- as.numeric(cfg$deepg4$min_auroc %||% 0.65)

test_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

# Mann-Whitney AUROC. Ties get mid-ranks, which is the correct handling.
auroc <- function(pos, neg) {
  pos <- pos[is.finite(pos)]; neg <- neg[is.finite(neg)]
  if (!length(pos) || !length(neg)) return(NA_real_)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))
}

if (!file.exists(pqs_f) || !file.exists(bg_f)) {
  message("DeepG4 outputs not present (run rules 11 and 15); writing empty tables.")
  readr::write_csv(data.frame(), tbl_path(cfg, "deepg4_sanity_tests.csv"))
  write_metrics(metrics_table(list("deepg4_available", FALSE,
    "rule 15 produced no scores, so DeepG4 has no measured discrimination on this data and must not be interpreted in rule 25")),
    tbl_path(cfg, "deepg4_sanity_metrics.csv"))
  quit(status = 0)
}

message("[STEP 1] Reading")
dg <- data.table::fread(pqs_f, showProgress = FALSE)
bg <- readRDS(bg_f)
message(sprintf("  %s PQS windows, %s background windows",
                format(nrow(dg), big.mark = ","), format(nrow(bg), big.mark = ",")))

# --- 1. The two AUROCs -----------------------------------------------------
message("[STEP 2] AUROC against each background arm")
au <- c(matched = NA_real_, unmatched = NA_real_)
for (armn in c("matched", "unmatched")) {
  # `armn`, not `arm`: a loop variable sharing the column's name would be masked
  # by the column inside the data.table i-expression and silently select nothing.
  neg <- bg[arm == armn, deepg4_prob]
  if (!length(neg)) { message("  ", armn, ": no windows; skipped"); next }
  a <- auroc(dg$deepg4_prob, neg)
  au[[armn]] <- a
  w <- safe_test(stats::wilcox.test(dg$deepg4_prob, neg), NULL)
  add_row(test = "deepg4_discrimination", background = armn,
          n_positive = nrow(dg), n_negative = length(neg),
          effect_size = a, effect_label = "AUROC (Mann-Whitney)",
          median_positive = stats::median(dg$deepg4_prob),
          median_negative = stats::median(neg),
          p_value = if (is.null(w)) NA_real_ else w$p.value)
  message(sprintf("  %-9s AUROC = %.4f  (median %.4f vs %.4f)",
                  armn, a, stats::median(dg$deepg4_prob), stats::median(neg)))
}

gc_gap <- if (all(is.finite(au))) au[["unmatched"]] - au[["matched"]] else NA_real_
if (is.finite(gc_gap))
  message(sprintf("  GC accounts for %.4f AUROC of the unmatched figure", gc_gap))

# The soft gate. Note what it does and does not do.
if (is.finite(au[["matched"]]) && au[["matched"]] < min_auroc)
  warning(sprintf(paste0(
    "DeepG4's AUROC against the GC-matched background is %.3f, below the %.2f set by ",
    "deepg4.min_auroc. Against the unmatched background it is %.3f, so %s. This does ",
    "NOT invalidate the workflow: pqsfinder and G4Hunter carry the primary G4 calls, ",
    "and DeepG4 enters Stage F only as a continuous ranking covariate. It does mean ",
    "that no result should rest on DeepG4 alone, and that the number belongs in the ",
    "text next to any DeepG4 figure. It is printed in the figure subtitle for exactly ",
    "that reason."),
    au[["matched"]], min_auroc, au[["unmatched"]],
    if (is.finite(gc_gap) && gc_gap > 0.15)
      "most of its apparent discrimination is GC composition"
    else "the shortfall is not explained by GC matching alone"), call. = FALSE)

# --- 2. Does DeepG4 track pqsfinder's score? ------------------------------
message("[STEP 3] DeepG4 against pqsfinder score")
rho <- NA_real_
if ("motif_score" %in% names(dg)) {
  ct <- safe_test(stats::cor.test(dg$deepg4_prob, dg$motif_score, method = "spearman",
                                  exact = FALSE), NULL)
  rho <- if (is.null(ct)) NA_real_ else unname(ct$estimate)
  add_row(test = "deepg4_vs_pqsfinder_score", background = NA_character_,
          n_positive = nrow(dg), n_negative = NA_integer_,
          effect_size = rho, effect_label = "Spearman rho",
          median_positive = stats::median(dg$deepg4_prob),
          median_negative = NA_real_,
          p_value = if (is.null(ct)) NA_real_ else ct$p.value)
  message(sprintf("  Spearman rho = %.4f", rho))
  # Two independent methods agreeing perfectly would mean one is a function of the
  # other, which for a CNN and a grammar-based scanner is not possible.
  if (is.finite(rho) && abs(rho) > 0.95)
    warning(sprintf(paste0(
      "DeepG4 and pqsfinder correlate at rho = %.3f. Two methods this different ",
      "should not agree that closely; check that deepg4_prob has not been joined ",
      "from the wrong column."), rho), call. = FALSE)
}

# --- 3. Figures ------------------------------------------------------------
message("[STEP 4] Figures")
cmp <- data.table::rbindlist(list(
  data.table::data.table(arm = "PQS windows", deepg4_prob = dg$deepg4_prob),
  bg[, .(arm = paste0("Background, ", arm), deepg4_prob)]
), fill = TRUE)
cmp[, arm := factor(arm, levels = c("PQS windows", "Background, matched",
                                    "Background, unmatched"))]
p_a <- ggplot(cmp[!is.na(arm)], aes(x = arm, y = deepg4_prob, fill = arm)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c("#D95F02", "#1B9E77", "grey60"), guide = "none") +
  labs(title = "DeepG4 discrimination of pqsfinder calls from genomic background",
       subtitle = sprintf(paste0(
         "AUROC %.3f vs GC-matched, %.3f vs unmatched%s. %s"),
         au[["matched"]], au[["unmatched"]],
         if (is.finite(gc_gap)) sprintf(" (GC accounts for %.3f)", gc_gap) else "",
         if (is.finite(au[["matched"]]) && au[["matched"]] >= min_auroc)
           sprintf("Above the %.2f threshold; DeepG4 is usable as a ranking covariate", min_auroc)
         else sprintf("BELOW the %.2f threshold — DeepG4 is a weak signal here and no result should rest on it alone", min_auroc)),
       x = NULL, y = "DeepG4 probability") +
  theme_pub()
save_plot(p_a, "deepg4_auroc", "04_folding", fig_root, width = 9, height = 5.5)

if ("motif_score" %in% names(dg)) {
  d2 <- data.table::copy(dg)
  d2[, score_bin := cut(motif_score, breaks = stats::quantile(
    motif_score, probs = seq(0, 1, 0.1), na.rm = TRUE),
    include.lowest = TRUE, dig.lab = 4)]
  p_s <- ggplot(d2[!is.na(score_bin)], aes(x = score_bin, y = deepg4_prob)) +
    geom_boxplot(outlier.shape = NA, fill = "#7570B3", alpha = 0.7) +
    labs(title = "DeepG4 probability by pqsfinder score decile",
         subtitle = sprintf("Spearman rho = %.3f over %s PQS. Two methods built on different principles; partial agreement is the expected result",
                            rho, format(nrow(dg), big.mark = ",")),
         x = "pqsfinder score decile", y = "DeepG4 probability") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  save_plot(p_s, "deepg4_by_pqs_score", "04_folding", fig_root, width = 10, height = 5)
}

topo_f <- tbl_path(cfg, "g4sp_topology.csv")
n_topo <- 0L
if (file.exists(topo_f)) {
  tp <- data.table::as.data.table(readr::read_csv(topo_f, show_col_types = FALSE))
  if ("g4sp_class" %in% names(tp) && any(!is.na(tp$g4sp_class))) {
    m <- merge(dg[, .(pqs_id, deepg4_prob)], tp[, .(pqs_id, g4sp_class)], by = "pqs_id")
    m <- m[!is.na(g4sp_class)]
    n_topo <- nrow(m)
    if (n_topo) {
      m[, g4sp_class := factor(g4sp_class, levels = topology_levels(cfg))]
      p_t <- ggplot(m[!is.na(g4sp_class)], aes(x = g4sp_class, y = deepg4_prob,
                                               fill = g4sp_class)) +
        geom_boxplot(outlier.shape = NA) +
        scale_fill_manual(values = topology_palette(cfg), guide = "none", drop = FALSE) +
        scale_x_discrete(labels = topology_labels(cfg), drop = FALSE) +
        labs(title = "DeepG4 probability by G4ShapePredictor topology",
             subtitle = sprintf("%s PQS with a topology call. 'Mixed' is G4SP declining to call, kept as its own level and never back-filled",
                                format(n_topo, big.mark = ",")),
             x = NULL, y = "DeepG4 probability") +
        theme_pub() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
      save_plot(p_t, "deepg4_by_topology", "04_folding", fig_root, width = 9, height = 5)
    }
  }
}

# --- 4. Tables -------------------------------------------------------------
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "deepg4_sanity_tests.csv"))

mt <- metrics_table(
  list("deepg4_available", TRUE, "rule 15 produced scores"),
  list("auroc_vs_gc_matched", sprintf("%.4f", au[["matched"]]),
       "the honest discrimination figure; gate is deepg4.min_auroc"),
  list("auroc_vs_unmatched", sprintf("%.4f", au[["unmatched"]]),
       "inflated by GC composition; meaningful only beside the matched value"),
  list("auroc_gc_attributable", if (is.finite(gc_gap)) sprintf("%.4f", gc_gap) else NA_character_,
       "unmatched minus matched — how much of the apparent discrimination is GC alone; > 0.15 means mostly GC"),
  list("gate_passed", is.finite(au[["matched"]]) && au[["matched"]] >= min_auroc,
       sprintf("TRUE if the GC-matched AUROC reaches %.2f; FALSE demotes DeepG4 to a ranking covariate but stops nothing", min_auroc)),
  list("spearman_vs_pqsfinder", if (is.finite(rho)) sprintf("%.4f", rho) else NA_character_,
       "agreement between DeepG4 and pqsfinder; partial agreement is expected of two different methods"),
  list("n_pqs_windows", nrow(dg), "positives"),
  list("n_background_matched", sum(bg$arm == "matched"), "GC-matched negatives"),
  list("n_background_unmatched", sum(bg$arm == "unmatched"), "unmatched negatives"),
  list("n_with_topology_SUPPL", n_topo, "PQS carrying a G4SP topology call")
)
write_metrics(mt, tbl_path(cfg, "deepg4_sanity_metrics.csv"))

message("\n17_deepg4_sanity.R done.")
