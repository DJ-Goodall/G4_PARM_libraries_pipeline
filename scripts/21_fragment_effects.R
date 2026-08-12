#!/usr/bin/env Rscript
# ============================================================================
# 21_fragment_effects.R   (system R)   --- Stage F ---
#
# The primary statistic: does a fragment containing a G4 have different autonomous
# promoter activity than a fragment from the SAME promoter that does not?
#
# WHY WITHIN-PROMOTER. Promoters differ enormously in activity for reasons that
# have nothing to do with G4s, and G4-rich promoters are not a random sample of
# promoters. Comparing G4-containing fragments to G4-free fragments across the
# whole library therefore mostly compares promoters, not G4s. Because the library
# tiles each promoter with a median of ~190 overlapping fragments, the comparison
# can be made inside a promoter, where promoter identity is held fixed by
# construction. That is what the (1 | promoter_id) term does, and it is why a
# sibling pipeline found essentially nothing at promoter level (Spearman 0.008)
# and a large effect at fragment level.
#
# WHAT ELSE IS ADJUSTED FOR, AND WHY EACH MATTERS:
#   gc_content      G4-forming sequence is GC-rich and GC independently predicts
#                   promoter activity. Without this term a G4 effect is partly a
#                   GC effect. The single most important covariate here.
#   fragment_length longer fragments contain a G4 more often by detection
#                   probability alone.
#   log10 pDNA      plasmid input abundance: a fragment present at higher copy
#                   number yields more cDNA reads.
#   log10 iPCR      barcode/molecule complexity: a distinct quantity from
#                   abundance, and the reason both are in the model.
#   position vs TSS G4s cluster near the TSS and activity varies with position.
#
# HOW TO READ THE OUTPUT. With millions of fragments almost any effect reaches
# p ~ 0, so the p-value carries little information. Read the effect size (log2
# activity units) and its confidence interval, and require the effect to replicate
# across cell lines (rule 26) and to survive the permutation nulls (rule 28).
# Every row of every table here carries an effect size beside its p-value.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz      (rule 20)
# Outputs:  results/tables/fragment_effects_tests.csv
#           results/tables/fragment_effects_lmm.csv
#           results/tables/promoter_effect_sizes.tsv.gz
#           results/figures/06_fragment_effects/{within_promoter_delta,
#             activity_by_g4_class,promoter_volcano}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(lme4); library(lmerTest)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/06_fragment_effects")
fig_root <- cfg$paths$figures %||% "results/figures"

ann_file <- tbl_path(cfg, "fragment_annotated.tsv.gz")
if (!file.exists(ann_file))
  stop("rule-20 output missing — run `annotate_fragments` first: ", ann_file)

st    <- cfg$statistics
cells <- cfg$cell_lines
lv    <- g4_class_levels(cfg)
norm_col <- cfg$normalization$column
ipcr_col <- cfg$counts$ipcr_column %||% "iPCR"
min_per_group <- as.integer(st$min_fragments_per_group %||% 3L)
min_promoters <- as.integer(st$min_promoters_for_test %||% 5L)

message("[STEP 1] Reading")
ann <- data.table::fread(ann_file, showProgress = FALSE)
message("  ", format(nrow(ann), big.mark = ","), " fragment-promoter pairs")
ann[, g4_class := factor(g4_class, levels = lv)]
ann[, has_g4 := g4_class != "none"]

test_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

# ===========================================================================
# A. Within-promoter paired comparison
# ===========================================================================
# The simplest form of the design, and the one that needs no distributional
# assumption: within each promoter, the mean activity of its G4-containing
# fragments minus the mean activity of its G4-free fragments. One number per
# promoter, then a paired test against zero across promoters.
message("[STEP 2] Within-promoter paired comparison")
delta_list <- list()
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol)),
           .(n_with = sum(has_g4), n_without = sum(!has_g4),
             mean_with = mean(get(acol)[has_g4]),
             mean_without = mean(get(acol)[!has_g4])),
           by = promoter_id]
  d <- d[n_with >= min_per_group & n_without >= min_per_group]
  d[, delta := mean_with - mean_without]
  d[, cell_line := cl]
  delta_list[[cl]] <- d
  message(sprintf("  %-6s %s promoters with >= %d fragments in both arms; median delta %+.4f log2",
                  cl, format(nrow(d), big.mark = ","), min_per_group,
                  stats::median(d$delta, na.rm = TRUE)))
  if (nrow(d) < min_promoters) {
    warning(sprintf(paste0(
      "Only %d promoters in %s have at least %d fragments in both the G4 and the ",
      "no-G4 arm, below the %d required. The within-promoter test is not run for ",
      "this cell line."), nrow(d), cl, min_per_group, min_promoters), call. = FALSE)
    next
  }
  w <- safe_test(stats::wilcox.test(d$delta, mu = 0, conf.int = TRUE), NULL)
  t_ <- safe_test(stats::t.test(d$delta, mu = 0), NULL)
  add_row(test = "within_promoter_paired_wilcoxon", cell_line = cl, frame = "reporter",
          n = nrow(d), effect_size = stats::median(d$delta, na.rm = TRUE),
          effect_label = "median within-promoter delta (log2 activity)",
          conf_low = if (is.null(w)) NA_real_ else w$conf.int[1],
          conf_high = if (is.null(w)) NA_real_ else w$conf.int[2],
          p_value = if (is.null(w)) NA_real_ else w$p.value)
  add_row(test = "within_promoter_paired_ttest", cell_line = cl, frame = "reporter",
          n = nrow(d), effect_size = cohens_dz(d$delta),
          effect_label = "Cohen's dz of the within-promoter delta",
          conf_low = if (is.null(t_)) NA_real_ else t_$conf.int[1],
          conf_high = if (is.null(t_)) NA_real_ else t_$conf.int[2],
          p_value = if (is.null(t_)) NA_real_ else t_$p.value)
}
deltas <- data.table::rbindlist(delta_list, fill = TRUE)

# ===========================================================================
# B. The mixed model
# ===========================================================================
message("[STEP 3] Within-promoter mixed model")
lmm_rows <- list()
max_frag <- st$max_lmm_fragments
covars <- st$covariates %||% character(0)

for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol))]
  # Only promoters that actually contain a contrast contribute anything to a
  # within-promoter term, so restricting to them makes the model both smaller and
  # honest about what it is estimating.
  keep_prom <- d[, .(v = length(unique(g4_class))), by = promoter_id][v > 1, promoter_id]
  d <- d[promoter_id %in% keep_prom]
  if (!nrow(d)) { message("  ", cl, ": no promoter has more than one G4 class"); next }

  # Stratified subsample by promoter, seeded, keeping every promoter represented.
  if (!is.null(max_frag) && !is.na(max_frag) && nrow(d) > as.numeric(max_frag)) {
    set.seed(as.integer(st$lmm_seed %||% 42L))
    frac <- as.numeric(max_frag) / nrow(d)
    d <- d[, .SD[sample(.N, max(2L, ceiling(.N * frac)))], by = promoter_id]
    message(sprintf("  %s: subsampled to %s pairs across %s promoters (seed %s)",
                    cl, format(nrow(d), big.mark = ","),
                    format(length(unique(d$promoter_id)), big.mark = ","),
                    st$lmm_seed %||% 42L))
  }

  d[, y := get(acol)]
  d[, log10_pdna := log10(get(norm_col) + 1)]
  d[, log10_ipcr := log10(get(ipcr_col) + 1)]
  d[, position_relative_to_tss_sc := as.numeric(scale(position_relative_to_tss))]
  d[, gc_content_sc := as.numeric(scale(gc_content))]
  d[, fragment_length_sc := as.numeric(scale(fragment_length))]

  # Build the formula from the configured covariate list, dropping any that are
  # entirely missing and SAYING SO rather than quietly fitting a different model.
  cov_map <- c(gc_content = "gc_content_sc", fragment_length = "fragment_length_sc",
               log10_pdna = "log10_pdna", log10_ipcr = "log10_ipcr",
               position_relative_to_tss = "position_relative_to_tss_sc")
  use <- character(0)
  for (cv in covars) {
    tgt <- cov_map[[cv]] %||% cv
    if (!tgt %in% names(d) || all(!is.finite(d[[tgt]]))) {
      warning(sprintf(paste0(
        "Covariate '%s' is unavailable or entirely missing, so it is DROPPED from ",
        "the %s model. The reported effect is therefore not adjusted for it."),
        cv, cl), call. = FALSE)
      next
    }
    use <- c(use, tgt)
  }
  fml <- stats::as.formula(paste("y ~ g4_class",
                                 if (length(use)) paste("+", paste(use, collapse = " + ")) else "",
                                 "+ (1 | promoter_id)"))
  message("  ", cl, ": ", deparse(fml))
  fit <- safe_test(lmerTest::lmer(fml, data = d,
                                  control = lme4::lmerControl(calc.derivs = FALSE)), NULL)
  if (is.null(fit)) {
    warning(sprintf("The mixed model failed to fit for %s; no LMM row is reported.", cl),
            call. = FALSE)
    next
  }
  co <- as.data.frame(summary(fit)$coefficients)
  icc <- lmm_icc(fit)
  ci <- safe_test(stats::confint(fit, method = "Wald", parm = grep("^g4_class",
                                                                  rownames(co), value = TRUE)), NULL)
  for (rn in grep("^g4_class", rownames(co), value = TRUE)) {
    lvl <- sub("^g4_class", "", rn)
    lmm_rows[[length(lmm_rows) + 1L]] <- data.frame(
      cell_line = cl, frame = "reporter", term = lvl,
      reference = lv[1], n_pairs = nrow(d),
      n_promoters = length(unique(d$promoter_id)),
      estimate_log2 = co[rn, "Estimate"], std_error = co[rn, "Std. Error"],
      conf_low = if (is.null(ci)) NA_real_ else ci[rn, 1],
      conf_high = if (is.null(ci)) NA_real_ else ci[rn, 2],
      t_value = co[rn, "t value"],
      p_value = co[rn, ncol(co)],
      icc_promoter = icc,
      covariates = paste(use, collapse = "+"),
      stringsAsFactors = FALSE)
    message(sprintf("    %-14s beta = %+.4f log2  [%.4f, %.4f]  ICC = %.3f",
                    lvl, co[rn, "Estimate"],
                    if (is.null(ci)) NA_real_ else ci[rn, 1],
                    if (is.null(ci)) NA_real_ else ci[rn, 2], icc))
  }
}
lmm <- dplyr::bind_rows(lmm_rows)
if (nrow(lmm)) {
  lmm <- add_padj(lmm)
  readr::write_csv(lmm, tbl_path(cfg, "fragment_effects_lmm.csv"))
  message("  wrote ", tbl_path(cfg, "fragment_effects_lmm.csv"))
} else {
  readr::write_csv(data.frame(), tbl_path(cfg, "fragment_effects_lmm.csv"))
}

# ===========================================================================
# C. Per-promoter effect sizes, for the volcano and for rule 26
# ===========================================================================
message("[STEP 4] Per-promoter effect sizes")
pe_list <- list()
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol))]
  pe <- d[, {
    a <- get(acol)[has_g4]; b <- get(acol)[!has_g4]
    if (length(a) >= min_per_group && length(b) >= min_per_group) {
      wt <- safe_test(stats::wilcox.test(a, b), NULL)
      .(n_with = length(a), n_without = length(b),
        delta = mean(a) - mean(b), cohens_d = cohens_d(a, b),
        p_value = if (is.null(wt)) NA_real_ else wt$p.value)
    } else .(n_with = length(a), n_without = length(b),
             delta = NA_real_, cohens_d = NA_real_, p_value = NA_real_)
  }, by = .(promoter_id, FEAT, gene_name)]
  pe <- pe[is.finite(p_value)]
  if (nrow(pe)) pe[, padj := stats::p.adjust(p_value, method = "BH")]
  pe[, cell_line := cl]
  pe_list[[cl]] <- pe
  message(sprintf("  %-6s %s promoters tested; %s with padj < %.2f",
                  cl, format(nrow(pe), big.mark = ","),
                  format(sum(pe$padj < (st$padj_threshold %||% 0.05), na.rm = TRUE),
                         big.mark = ","), st$padj_threshold %||% 0.05))
}
pes <- data.table::rbindlist(pe_list, fill = TRUE)
data.table::fwrite(pes, tbl_path(cfg, "promoter_effect_sizes.tsv.gz"), sep = "\t")

# ===========================================================================
# D. Tests table
# ===========================================================================
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) {
  tests <- add_padj(tests)
  readr::write_csv(tests, tbl_path(cfg, "fragment_effects_tests.csv"))
  print(tests[, c("test", "cell_line", "n", "effect_size", "p_value", "padj")])
} else {
  readr::write_csv(data.frame(), tbl_path(cfg, "fragment_effects_tests.csv"))
  warning("No within-promoter test produced a row; check the coverage thresholds.",
          call. = FALSE)
}

# ===========================================================================
# E. Figures
# ===========================================================================
message("[STEP 5] Figures")
pal <- cell_palette(cfg)

if (nrow(deltas)) {
  deltas[, cell_line := factor(cell_line, levels = cells)]
  med <- deltas[, .(m = stats::median(delta, na.rm = TRUE), n = .N), by = cell_line]
  p_d <- ggplot(deltas, aes(x = delta, colour = cell_line)) +
    geom_density(linewidth = 0.8) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    scale_colour_manual(values = pal, labels = cell_labels(cfg), name = NULL) +
    labs(title = "Within-promoter effect of containing a G4",
         subtitle = paste0("median delta: ",
                           paste(sprintf("%s %+.3f (n=%s)", med$cell_line, med$m,
                                         format(med$n, big.mark = ",")), collapse = "  |  "),
                           " log2 activity"),
         x = "mean(activity | G4) - mean(activity | no G4), per promoter",
         y = "Density") +
    theme_pub()
  save_plot(p_d, "within_promoter_delta", "06_fragment_effects", fig_root,
            width = 9, height = 5)
}

set.seed(2026)
sm <- ann[sample(.N, min(.N, 4e5))]
al <- data.table::melt(sm, id.vars = "g4_class",
                       measure.vars = intersect(paste0("activity_", cells), names(sm)),
                       variable.name = "cell_line", value.name = "activity")
al$cell_line <- factor(sub("^activity_", "", as.character(al$cell_line)), levels = cells)
al <- al[is.finite(activity)]
p_ac <- ggplot(al, aes(x = g4_class, y = activity, fill = g4_class)) +
  geom_boxplot(outlier.shape = NA) +
  facet_wrap(~cell_line) +
  scale_fill_manual(values = g4_class_palette(cfg), guide = "none") +
  scale_x_discrete(labels = g4_class_labels(cfg), drop = FALSE) +
  coord_cartesian(ylim = stats::quantile(al$activity, c(0.01, 0.99))) +
  labs(title = "Fragment activity by G4 strand class (reporter frame)",
       subtitle = "Unadjusted view. The adjusted, within-promoter estimates are in fragment_effects_lmm.csv — read those, not this",
       x = NULL, y = "log2 activity") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p_ac, "activity_by_g4_class", "06_fragment_effects", fig_root,
          width = 12, height = 5)

if (nrow(pes)) {
  pes[, cell_line := factor(cell_line, levels = cells)]
  pv <- pes[is.finite(padj) & is.finite(delta)]
  pv[, sig := padj < (st$padj_threshold %||% 0.05)]
  p_v <- ggplot(pv, aes(x = delta, y = -log10(padj), colour = sig)) +
    geom_point(size = 0.5, alpha = 0.4) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    facet_wrap(~cell_line) +
    scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "#D95F02"),
                        labels = c("ns", sprintf("padj < %.2f", st$padj_threshold %||% 0.05)),
                        name = NULL) +
    labs(title = "Per-promoter G4 effect",
         subtitle = sprintf("%s promoters tested per cell line; %s significant. Effect size on the x axis is the interpretable quantity",
                            format(nrow(pv) / length(cells), big.mark = ","),
                            format(sum(pv$sig), big.mark = ",")),
         x = "mean(activity | G4) - mean(activity | no G4) (log2)",
         y = expression(-log[10]~padj)) +
    theme_pub()
  save_plot(p_v, "promoter_volcano", "06_fragment_effects", fig_root,
            width = 12, height = 5)
}

message("\n21_fragment_effects.R done.")
