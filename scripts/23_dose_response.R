#!/usr/bin/env Rscript
# ============================================================================
# 23_dose_response.R   (system R)   --- Stage F ---
#
# Is the G4 effect graded? A binary "has a G4 / has no G4" contrast can be driven
# by anything correlated with containing a motif. A monotone relationship between
# activity and how STRONG the G4 signal is, is much harder to produce by accident,
# and it is the shape of the curve rather than its significance that carries the
# information.
#
# Four continuous predictors, each measuring something different:
#   max_pqs_score            pqsfinder's stability score — grammar-based
#   g4h_max                  signed G4Hunter maximum — composition-based, and its
#                            SIGN is strand, so the curve should not be symmetric
#                            about zero if the strand hypothesis holds
#   deepg4_max_prob_tile     a CNN's folding probability — independent of both
#   n_g4                     how many motifs the fragment contains
#
# WITHIN PROMOTER, ALWAYS. The response modelled is activity MINUS that promoter's
# mean activity in the same cell line. Promoters differ by orders of magnitude for
# reasons unrelated to G4s, so an uncentred dose curve mostly traces the fact that
# G4-rich promoters are different promoters. Centring is the continuous analogue of
# the (1 | promoter_id) term in rule 21 and makes the two directly comparable.
#
# GAM RATHER THAN A LINE because the interesting failure mode is non-monotonicity
# — an effect that appears only above a score threshold, or one that reverses. A
# linear fit cannot show either. A binned-mean overlay is drawn beside every smooth
# so the reader can see the data the smooth was fitted to.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz   (rule 20)
#           results/tables/fragment_deepg4.tsv.gz      (rule 15, optional)
# Outputs:  results/tables/dose_response_tests.csv
#           results/tables/dose_response_curves.tsv.gz
#           results/figures/06_fragment_effects/dose_response_{pqs_score,g4hunter,
#             deepg4,n_g4}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2); library(mgcv)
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

dr    <- cfg$dose_response
cells <- cfg$cell_lines
gam_k <- as.integer(dr$gam_k %||% 8L)
n_bin <- as.integer(dr$n_bins_binned_arm %||% 20L)
max_rows <- as.numeric(dr$max_gam_rows %||% 3e5)
seed  <- as.integer(cfg$statistics$lmm_seed %||% 42L)

message("[STEP 1] Reading")
ann <- data.table::fread(ann_file, showProgress = FALSE)
dg_file <- tbl_path(cfg, "fragment_deepg4.tsv.gz")
if (file.exists(dg_file)) {
  dgt <- data.table::fread(dg_file, showProgress = FALSE)
  if ("deepg4_max_prob_tile" %in% names(dgt))
    ann <- merge(ann, dgt[, .(fragment_id, deepg4_max_prob_tile, deepg4_max_prob_pqs)],
                 by = "fragment_id", all.x = TRUE)
}
message("  ", format(nrow(ann), big.mark = ","), " fragment-promoter pairs")

# --- 1. Centre activity within promoter ----------------------------------
message("[STEP 2] Centring activity within promoter")
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  ann[, (paste0("centred_", cl)) := get(acol) - mean(get(acol), na.rm = TRUE),
      by = promoter_id]
}

predictors <- list(
  list(col = "max_pqs_score", label = "pqsfinder score of the strongest contained G4",
       # `== TRUE` is not redundant: `DT[eval(quote(overlaps_g4))]` reduces to a bare
       # symbol in i, and data.table then looks for it in the CALLING scope rather
       # than among the columns, so it errors out instead of filtering rows. The
       # comparison form is also the optimised one. Same for any subset added here.
       fig = "pqs_score", subset = quote(overlaps_g4 == TRUE)),
  list(col = "g4h_max", label = "signed G4Hunter maximum (sign = which strand is G-rich)",
       fig = "g4hunter", subset = TRUE),
  list(col = "deepg4_max_prob_tile", label = "DeepG4 maximum probability across the fragment",
       fig = "deepg4", subset = TRUE),
  list(col = "n_g4", label = "number of G4 motifs contained",
       fig = "n_g4", subset = TRUE)
)

test_rows <- list(); curve_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

set.seed(seed)
for (pr in predictors) {
  if (!pr$col %in% names(ann)) {
    message("[skip] ", pr$col, " is not in the annotated table (its upstream rule did not run)")
    next
  }
  message("[STEP 3] ", pr$col)
  for (cl in cells) {
    ycol <- paste0("centred_", cl)
    if (!ycol %in% names(ann)) next
    d <- if (isTRUE(pr$subset)) ann else ann[eval(pr$subset)]
    d <- d[is.finite(get(ycol)) & is.finite(get(pr$col)),
           .(x = get(pr$col), y = get(ycol))]
    if (nrow(d) < 100) {
      message(sprintf("  %-6s only %d usable rows; skipped", cl, nrow(d)))
      next
    }

    # Monotone association, on everything.
    ct <- safe_test(stats::cor.test(d$x, d$y, method = "spearman", exact = FALSE), NULL)
    rho <- if (is.null(ct)) NA_real_ else unname(ct$estimate)

    # Top-vs-bottom decile: an interpretable effect size in log2 units, which a
    # correlation coefficient is not.
    qs <- stats::quantile(d$x, c(0.1, 0.9), na.rm = TRUE)
    lo <- d$y[d$x <= qs[[1]]]; hi <- d$y[d$x >= qs[[2]]]
    dec_delta <- if (length(lo) && length(hi)) mean(hi) - mean(lo) else NA_real_
    dcd <- if (length(lo) > 1 && length(hi) > 1) cohens_d(hi, lo) else NA_real_

    add_row(predictor = pr$col, cell_line = cl, n = nrow(d),
            effect_size = dec_delta,
            effect_label = "top decile minus bottom decile, log2 activity (within promoter)",
            cohens_d = dcd, spearman_rho = rho,
            p_value = if (is.null(ct)) NA_real_ else ct$p.value)
    message(sprintf("  %-6s n = %-9s rho = %+.4f  top-bottom decile = %+.4f log2",
                    cl, format(nrow(d), big.mark = ","), rho, dec_delta))

    # The smooth, on a seeded subsample if needed.
    ds <- if (nrow(d) > max_rows) d[sample(.N, max_rows)] else d
    fit <- safe_test(mgcv::gam(y ~ s(x, k = gam_k), data = ds), NULL)
    if (!is.null(fit)) {
      grid <- data.frame(x = seq(stats::quantile(ds$x, 0.005),
                                 stats::quantile(ds$x, 0.995), length.out = 200))
      pv <- stats::predict(fit, newdata = grid, se.fit = TRUE)
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(
        predictor = pr$col, cell_line = cl, arm = "gam",
        x = grid$x, y = as.numeric(pv$fit), se = as.numeric(pv$se.fit),
        n_fit = nrow(ds), stringsAsFactors = FALSE)
      s_tab <- summary(fit)$s.table
      add_row(predictor = pr$col, cell_line = cl, n = nrow(ds),
              effect_size = as.numeric(s_tab[1, "edf"]),
              effect_label = "GAM effective degrees of freedom (1 = a straight line; > 2 = a shape a line would miss)",
              cohens_d = NA_real_, spearman_rho = NA_real_,
              p_value = as.numeric(s_tab[1, "p-value"]))
    }

    # The binned arm, so the smooth can be checked against the data.
    brk <- unique(stats::quantile(d$x, probs = seq(0, 1, length.out = n_bin + 1), na.rm = TRUE))
    if (length(brk) > 2) {
      d[, bin := cut(x, brk, include.lowest = TRUE)]
      # as.numeric around the median is required, not decorative: two of these
      # predictors are integer (max_pqs_score, n_g4), and median() of an integer
      # vector returns integer for an odd-sized group and double for an even-sized
      # one. data.table demands one type per column across groups, so the bare form
      # dies on whichever bin first has an even count -- "Column 1 of result for
      # group 4 is type 'integer' but expecting type 'double'".
      bm <- d[, .(x = as.numeric(stats::median(x)), y = mean(y),
                  se = stats::sd(y) / sqrt(.N), n_fit = .N),
              by = bin][, bin := NULL]
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(
        predictor = pr$col, cell_line = cl, arm = "binned", bm, stringsAsFactors = FALSE)
    }
  }
}

# --- 2. Tables -------------------------------------------------------------
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "dose_response_tests.csv"))
curves <- dplyr::bind_rows(curve_rows)
data.table::fwrite(curves, tbl_path(cfg, "dose_response_curves.tsv.gz"), sep = "\t")
message("  wrote ", nrow(tests), " tests and ", nrow(curves), " curve points")

# --- 3. Figures ------------------------------------------------------------
message("[STEP 4] Figures")
pal <- cell_palette(cfg)
for (pr in predictors) {
  cc <- curves[curves$predictor == pr$col, ]
  if (!nrow(cc)) next
  cc$cell_line <- factor(cc$cell_line, levels = cells)
  gm <- cc[cc$arm == "gam", ]; bn <- cc[cc$arm == "binned", ]
  tt <- tests[tests$predictor == pr$col &
                grepl("^top decile", tests$effect_label), ]
  sub <- paste(sprintf("%s: rho %+.3f, top-bottom decile %+.3f log2",
                       tt$cell_line, tt$spearman_rho, tt$effect_size), collapse = "   |   ")

  p <- ggplot() +
    { if (nrow(bn)) geom_point(data = bn, aes(x = x, y = y, colour = cell_line),
                               size = 1.6, alpha = 0.65) } +
    { if (nrow(gm)) geom_ribbon(data = gm, aes(x = x, ymin = y - 2 * se, ymax = y + 2 * se,
                                               fill = cell_line), alpha = 0.15) } +
    { if (nrow(gm)) geom_line(data = gm, aes(x = x, y = y, colour = cell_line),
                              linewidth = 0.9) } +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
    scale_colour_manual(values = pal, labels = cell_labels(cfg), name = NULL, drop = FALSE) +
    scale_fill_manual(values = pal, guide = "none", drop = FALSE) +
    labs(title = paste0("Activity against ", pr$label),
         subtitle = paste0("Within promoter (activity minus that promoter's mean). ",
                           "Points are binned means; line is a GAM smooth with 2 SE. ", sub),
         x = pr$label, y = "Within-promoter activity (log2)") +
    theme_pub()
  save_plot(p, paste0("dose_response_", pr$fig), "06_fragment_effects", fig_root,
            width = 10, height = 5.5)
}

# The G4Hunter curve carries the strand question in its shape, so it gets a second
# figure that makes the asymmetry about zero explicit rather than leaving it to
# the eye.
if ("g4h_max" %in% names(ann)) {
  gh <- curves[curves$predictor == "g4h_max" & curves$arm == "binned", ]
  if (nrow(gh)) {
    gh$cell_line <- factor(gh$cell_line, levels = cells)
    gh$side <- ifelse(gh$x >= 0, "G-rich on the plus strand", "C-rich on the plus strand")
    p_sym <- ggplot(gh, aes(x = abs(x), y = y, colour = cell_line, linetype = side)) +
      geom_line(linewidth = 0.8) + geom_point(size = 1.3) +
      geom_hline(yintercept = 0, linetype = 3, colour = "grey45") +
      scale_colour_manual(values = pal, labels = cell_labels(cfg), name = NULL, drop = FALSE) +
      scale_linetype_manual(values = c(1, 2), name = NULL) +
      labs(title = "G4Hunter dose response, folded about zero",
           subtitle = paste0("If G4 potential acted through strand, the two lines would ",
                             "separate; if it acted through GC composition alone, they ",
                             "would coincide. Read this beside the strand tests in rule 22"),
           x = "|signed G4Hunter maximum|", y = "Within-promoter activity (log2)") +
      theme_pub()
    save_plot(p_sym, "dose_response_g4hunter_folded", "06_fragment_effects", fig_root,
              width = 10, height = 5.5)
  }
}

message("\n23_dose_response.R done.")
