#!/usr/bin/env Rscript
# ============================================================================
# 22_strand_effects.R   (system R)   --- Stage F ---
#
# THE HEADLINE TEST. Does the effect of containing a G4 depend on which strand the
# G4 is on -- the template strand, in the polymerase's path, or the non-template
# strand, which is displaced during transcription and free to fold?
#
# Reported in both strand frames, side by side, because they answer different
# questions (see the header of 20_annotate_fragments.R):
#   reporter frame  transcription runs along the fragment's CLONED orientation.
#                   This is the frame the measured activity can respond to.
#                   PRIMARY.
#   promoter frame  transcription runs along the promoter's native strand. Speaks
#                   to the endogenous locus. SECONDARY, and necessarily diluted:
#                   because the library is cloned in both orientations, for about
#                   half the assignments this frame is the mirror image of the
#                   causal one.
#
# The comparison between the two frames is itself informative. If a strand effect
# is real and mechanistic, it should be larger in the reporter frame. If it is
# equally large in both, that argues the classification is picking up something
# about the sequence rather than about transcription direction.
#
# Each contrast is run WITHIN promoter, so a template-vs-non-template comparison
# is made between fragments of the same promoter wherever possible.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz      (rule 20)
# Outputs:  results/tables/strand_effects_tests.csv
#           results/tables/strand_effects_lmm.csv
#           results/figures/07_strand/{strand_effect_forest,
#             within_promoter_strand_delta,frame_comparison}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(lme4); library(lmerTest)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/07_strand")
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
message("  ", format(nrow(ann), big.mark = ","), " pairs")

frames <- c(reporter = "g4_class", promoter = "g4_class_promoter")
frames <- frames[frames %in% names(ann)]
if (!length(frames)) stop("Neither g4_class nor g4_class_promoter is present in ", ann_file)

test_rows <- list(); lmm_rows <- list(); delta_rows <- list()

for (fr_name in names(frames)) {
  ccol <- frames[[fr_name]]
  message("[STEP 2] Frame: ", fr_name, "  (", ccol, ")")
  ann[, cls := factor(get(ccol), levels = lv)]

  # --- A. Within-promoter template vs non-template ------------------------
  # The directional test. Restricted to fragments that carry a G4 on exactly one
  # strand: "both" is a mixture and "none" is the wrong comparison for a question
  # about strand.
  for (cl in cells) {
    acol <- paste0("activity_", cl)
    if (!acol %in% names(ann)) next
    d <- ann[is.finite(get(acol)) & cls %in% c("template", "nontemplate")]
    if (!nrow(d)) next
    pp <- d[, .(n_t = sum(cls == "template"), n_n = sum(cls == "nontemplate"),
                mean_t = mean(get(acol)[cls == "template"]),
                mean_n = mean(get(acol)[cls == "nontemplate"])),
            by = promoter_id]
    pp <- pp[n_t >= min_per_group & n_n >= min_per_group]
    if (nrow(pp) < min_promoters) {
      message(sprintf("  %-6s %s only %d promoters have >= %d fragments on BOTH strands; skipped",
                      cl, fr_name, nrow(pp), min_per_group))
      next
    }
    pp[, delta := mean_t - mean_n]
    pp[, `:=`(cell_line = cl, frame = fr_name)]
    delta_rows[[length(delta_rows) + 1L]] <- pp
    w <- safe_test(stats::wilcox.test(pp$delta, mu = 0, conf.int = TRUE), NULL)
    test_rows[[length(test_rows) + 1L]] <- data.frame(
      test = "within_promoter_template_vs_nontemplate", frame = fr_name,
      cell_line = cl, n = nrow(pp),
      effect_size = stats::median(pp$delta, na.rm = TRUE),
      effect_label = "median within-promoter (template - non-template) log2 activity",
      conf_low = if (is.null(w)) NA_real_ else w$conf.int[1],
      conf_high = if (is.null(w)) NA_real_ else w$conf.int[2],
      cohens_dz = cohens_dz(pp$delta),
      p_value = if (is.null(w)) NA_real_ else w$p.value,
      stringsAsFactors = FALSE)
    message(sprintf("  %-6s %-8s n=%s promoters  median(template - non-template) = %+.4f log2",
                    cl, fr_name, format(nrow(pp), big.mark = ","),
                    stats::median(pp$delta, na.rm = TRUE)))
  }

  # --- B. Mixed model with all four classes -----------------------------
  for (cl in cells) {
    acol <- paste0("activity_", cl)
    if (!acol %in% names(ann)) next
    d <- ann[is.finite(get(acol))]
    keep_prom <- d[, .(v = length(unique(cls))), by = promoter_id][v > 1, promoter_id]
    d <- d[promoter_id %in% keep_prom]
    if (!nrow(d)) next
    max_frag <- st$max_lmm_fragments
    if (!is.null(max_frag) && !is.na(max_frag) && nrow(d) > as.numeric(max_frag)) {
      set.seed(as.integer(st$lmm_seed %||% 42L))
      frac <- as.numeric(max_frag) / nrow(d)
      d <- d[, .SD[sample(.N, max(2L, ceiling(.N * frac)))], by = promoter_id]
    }
    d[, y := get(acol)]
    d[, log10_pdna := log10(get(norm_col) + 1)]
    d[, log10_ipcr := log10(get(ipcr_col) + 1)]
    d[, gc_sc := as.numeric(scale(gc_content))]
    d[, len_sc := as.numeric(scale(fragment_length))]
    d[, pos_sc := as.numeric(scale(position_relative_to_tss))]
    fml <- y ~ cls + gc_sc + len_sc + log10_pdna + log10_ipcr + pos_sc + (1 | promoter_id)
    fit <- safe_test(lmerTest::lmer(fml, data = d,
                                    control = lme4::lmerControl(calc.derivs = FALSE)), NULL)
    if (is.null(fit)) {
      warning(sprintf("The strand mixed model failed to fit for %s (%s frame).", cl, fr_name),
              call. = FALSE)
      next
    }
    co <- as.data.frame(summary(fit)$coefficients)
    ci <- safe_test(stats::confint(fit, method = "Wald",
                                   parm = grep("^cls", rownames(co), value = TRUE)), NULL)
    for (rn in grep("^cls", rownames(co), value = TRUE)) {
      lmm_rows[[length(lmm_rows) + 1L]] <- data.frame(
        frame = fr_name, cell_line = cl, term = sub("^cls", "", rn),
        reference = lv[1], n_pairs = nrow(d),
        n_promoters = length(unique(d$promoter_id)),
        estimate_log2 = co[rn, "Estimate"], std_error = co[rn, "Std. Error"],
        conf_low = if (is.null(ci)) NA_real_ else ci[rn, 1],
        conf_high = if (is.null(ci)) NA_real_ else ci[rn, 2],
        p_value = co[rn, ncol(co)], icc_promoter = lmm_icc(fit),
        stringsAsFactors = FALSE)
    }
  }
}
ann[, cls := NULL]

# --- Write ---------------------------------------------------------------
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) {
  tests <- add_padj(tests)
  readr::write_csv(tests, tbl_path(cfg, "strand_effects_tests.csv"))
  print(tests[, c("test", "frame", "cell_line", "n", "effect_size", "p_value", "padj")])
} else {
  readr::write_csv(data.frame(), tbl_path(cfg, "strand_effects_tests.csv"))
  warning(paste0(
    "No within-promoter strand contrast could be run: no promoter has at least ",
    min_per_group, " fragments carrying a G4 on the template strand AND at least ",
    min_per_group, " carrying one on the non-template strand. The strand question ",
    "cannot be answered within promoters at this coverage — say so rather than ",
    "falling back on an across-promoter comparison, which confounds strand with ",
    "promoter identity."), call. = FALSE)
}
lmm <- dplyr::bind_rows(lmm_rows)
if (nrow(lmm)) {
  lmm <- add_padj(lmm)
  readr::write_csv(lmm, tbl_path(cfg, "strand_effects_lmm.csv"))
} else readr::write_csv(data.frame(), tbl_path(cfg, "strand_effects_lmm.csv"))

# --- Figures -------------------------------------------------------------
message("[STEP 3] Figures")
if (nrow(lmm)) {
  lmm$term <- factor(lmm$term, levels = setdiff(lv, lv[1]))
  lmm$cell_line <- factor(lmm$cell_line, levels = cells)
  p_f <- ggplot(lmm, aes(x = estimate_log2, y = term, colour = cell_line,
                         shape = frame)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    # geom_errorbarh() is deprecated as of ggplot2 4.0.0; orientation = "y" is the
    # replacement and `width` is what `height` became. Verified to produce identical
    # geometry, dodge included.
    geom_errorbar(aes(xmin = conf_low, xmax = conf_high), orientation = "y",
                  width = 0.18, position = position_dodge(width = 0.6)) +
    geom_point(size = 2.2, position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL) +
    scale_y_discrete(labels = g4_class_labels(cfg)) +
    labs(title = "Adjusted effect of a G4, by strand class and frame",
         subtitle = sprintf("Within-promoter mixed model, reference = %s. Adjusted for GC, length, pDNA, iPCR and position. Read the effect size, not the stars",
                            g4_class_labels(cfg)[[lv[1]]]),
         x = "Effect on log2 activity (95% Wald CI)", y = NULL, shape = "Frame") +
    theme_pub()
  save_plot(p_f, "strand_effect_forest", "07_strand", fig_root, width = 10, height = 5)

  # The frame comparison: reporter on x, promoter on y, one point per
  # cell line x class. A mechanistic strand effect should sit off the diagonal,
  # larger in the reporter frame.
  wide <- lmm %>%
    dplyr::select(frame, cell_line, term, estimate_log2) %>%
    tidyr::pivot_wider(names_from = frame, values_from = estimate_log2)
  if (all(c("reporter", "promoter") %in% names(wide))) {
    p_fc <- ggplot(wide, aes(x = reporter, y = promoter, colour = cell_line,
                             shape = term)) +
      geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey80") +
      geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey80") +
      geom_point(size = 3) +
      scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL) +
      labs(title = "Reporter frame vs promoter frame",
           subtitle = "The reporter frame is the causal one: transcription in the assay runs along the cloned orientation. Points on the diagonal argue the classification tracks sequence, not transcription direction",
           x = "Effect in the reporter frame (log2)",
           y = "Effect in the promoter frame (log2)", shape = "Class") +
      theme_pub()
    save_plot(p_fc, "frame_comparison", "07_strand", fig_root, width = 8, height = 6)
  }
}

if (length(delta_rows)) {
  dd <- data.table::rbindlist(delta_rows, fill = TRUE)
  dd[, cell_line := factor(cell_line, levels = cells)]
  med <- dd[, .(m = stats::median(delta, na.rm = TRUE), n = .N), by = .(cell_line, frame)]
  p_d <- ggplot(dd, aes(x = delta, colour = cell_line, linetype = frame)) +
    geom_density(linewidth = 0.8) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL) +
    labs(title = "Within-promoter template vs non-template difference",
         subtitle = paste0("median: ", paste(sprintf("%s/%s %+.3f", med$cell_line, med$frame, med$m),
                                             collapse = "  |  "), " log2 activity"),
         x = "mean(activity | template G4) - mean(activity | non-template G4), per promoter",
         y = "Density", linetype = "Frame") +
    theme_pub()
  save_plot(p_d, "within_promoter_strand_delta", "07_strand", fig_root,
            width = 9, height = 5)
}

message("\n22_strand_effects.R done.")
