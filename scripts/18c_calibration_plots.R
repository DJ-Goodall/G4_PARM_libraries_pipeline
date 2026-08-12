#!/usr/bin/env Rscript
# ============================================================================
# 18c_calibration_plots.R   (system R)   --- Stage D, topology calibration ---
#
# Turn the two calibration tables (rules 18a, 18b) into figures that carry their
# own verdict, and into the metrics table that records whether the topology layer
# passed its positive control.
#
# The figures are SELF-LABELLING on purpose: the control accuracy and the size of
# the composition swing go in the subtitles, so a reader who sees only the figure
# still sees the caveat. A warning in a log reaches nobody.
#
# Inputs:   results/tables/topology_precision_sweep.csv        (rule 18a)
#           results/tables/g4sp_control_benchmark.csv          (rule 18b)
#           results/tables/control_benchmark_by_precision.csv  (rule 18b)
# Outputs:  results/tables/g4sp_calibration_metrics.csv
#           results/figures/08_topology/{topology_precision_sweep,
#             control_benchmark,control_accuracy_by_precision}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2); library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/08_topology")
fig_root <- cfg$paths$figures %||% "results/figures"

sweep_f <- tbl_path(cfg, "topology_precision_sweep.csv")
bench_f <- tbl_path(cfg, "g4sp_control_benchmark.csv")
bprec_f <- tbl_path(cfg, "control_benchmark_by_precision.csv")
min_correct <- as.integer(cfg$calibration$min_controls_correct %||% 8L)
tl <- topology_levels(cfg); tlab <- topology_labels(cfg); tpal <- topology_palette(cfg)

read_or_empty <- function(p) if (file.exists(p)) readr::read_csv(p, show_col_types = FALSE) else
  data.frame()

sweep <- read_or_empty(sweep_f)
bench <- read_or_empty(bench_f)
bprec <- read_or_empty(bprec_f)

# --- 1. The precision sweep -----------------------------------------------
span <- NA_real_
if (nrow(sweep) && "frac_parallel" %in% names(sweep)) {
  message("[STEP 1] Precision sweep (", nrow(sweep), " settings)")
  long <- sweep %>%
    dplyr::select(precision, dplyr::starts_with("frac_")) %>%
    tidyr::pivot_longer(-precision, names_to = "topology", values_to = "fraction") %>%
    dplyr::mutate(topology = sub("^frac_", "", topology))
  long$topology <- factor(long$topology, levels = intersect(tl, unique(long$topology)))
  long$precision <- factor(long$precision, levels = sweep$precision)
  span <- max(sweep$frac_parallel, na.rm = TRUE) - min(sweep$frac_parallel, na.rm = TRUE)

  p_s <- ggplot(long, aes(x = precision, y = fraction, fill = topology)) +
    geom_col() +
    scale_fill_manual(values = tpal, labels = tlab, name = NULL, drop = FALSE) +
    labs(title = "Topology composition across the G4SP precision grid",
         subtitle = sprintf(paste0(
           "n = %s PQS. The parallel fraction moves by %.3f across the grid — %s. ",
           "Configured setting: g4sp.precision = %s"),
           format(sweep$n[1], big.mark = ","), span,
           if (is.finite(span) && span > 0.25)
             "large enough that the composition is substantially a threshold choice"
           else "small, so the composition is a property of the motifs rather than the cut-off",
           as.character(cfg$g4sp$precision)),
         x = "G4SP precision setting", y = "Fraction of PQS") +
    theme_pub()
  save_plot(p_s, "topology_precision_sweep", "08_topology", fig_root, width = 9, height = 5)

  if (is.finite(span) && span > 0.25)
    warning(sprintf(paste0(
      "The parallel fraction moves by %.3f across the precision grid. The topology ",
      "composition is therefore substantially a consequence of g4sp.precision rather ",
      "than of the sequences. Report any composition figure with the precision named, ",
      "and prefer topology_precision_sweep.csv to any single row of it."), span),
      call. = FALSE)
} else {
  message("[STEP 1] No precision sweep table; skipping (run rule 18a)")
}

# --- 2. The control benchmark ---------------------------------------------
n_correct <- NA_integer_; n_ctrl <- NA_integer_
if (nrow(bench) && "correct" %in% names(bench)) {
  message("[STEP 2] Control benchmark")
  n_correct <- sum(bench$correct, na.rm = TRUE); n_ctrl <- nrow(bench)
  message(sprintf("  %d / %d literature controls reproduced", n_correct, n_ctrl))

  b <- bench %>%
    dplyr::mutate(name = factor(name, levels = rev(name)),
                  outcome = ifelse(correct, "Correct", "Missed"))
  p_b <- ggplot(b, aes(x = confidence, y = name, fill = outcome)) +
    geom_col() +
    geom_text(aes(label = sprintf("%s -> %s", reported_topology, predicted_topology)),
              hjust = -0.03, size = 3) +
    scale_fill_manual(values = c(Correct = "#1B9E77", Missed = "#D95F02"), name = NULL) +
    coord_cartesian(xlim = c(0, 1.45)) +
    labs(title = "G4ShapePredictor on literature controls with structurally determined topology",
         subtitle = sprintf(paste0(
           "%d / %d correct at g4sp.precision = %s (gate: >= %d). %s"),
           n_correct, n_ctrl, as.character(cfg$g4sp$precision), min_correct,
           if (n_correct >= min_correct)
             "The topology layer passes its positive control."
           else "BELOW THE GATE — treat every topology call in rule 24 as exploratory."),
         x = "Classifier confidence (max class probability)", y = NULL) +
    theme_pub()
  save_plot(p_b, "control_benchmark", "08_topology", fig_root, width = 10, height = 6)

  if (n_correct < min_correct)
    warning(sprintf(paste0(
      "G4ShapePredictor reproduced only %d of %d literature controls, below the %d ",
      "required by calibration.min_controls_correct. The topology layer has failed its ",
      "positive control: the classes it assigns genome-wide are not demonstrably the ",
      "classes structural work would assign. Rule 24's output stands as descriptive ",
      "only, and no topology-specific activity claim should be made from it until the ",
      "benchmark passes. Check control_benchmark_by_precision.csv first — if accuracy ",
      "is higher elsewhere on the grid then g4sp.precision is mis-set rather than the ",
      "classifier being wrong."), n_correct, n_ctrl, min_correct), call. = FALSE)
} else {
  message("[STEP 2] No control benchmark table; skipping (run rule 18b)")
}

# --- 3. Accuracy across the grid ------------------------------------------
best_prec <- NA_character_
if (nrow(bprec) && "accuracy" %in% names(bprec)) {
  message("[STEP 3] Accuracy by precision")
  bprec$precision <- factor(bprec$precision, levels = bprec$precision)
  best_prec <- as.character(bprec$precision[which.max(bprec$accuracy)])
  p_a <- ggplot(bprec, aes(x = precision, y = accuracy, group = 1)) +
    geom_line(colour = "grey50") +
    geom_point(aes(size = n_mixed), colour = "#7570B3") +
    geom_hline(yintercept = min_correct / max(bprec$n, na.rm = TRUE),
               linetype = 2, colour = "#D95F02") +
    scale_size_continuous(name = "abstentions\n(mixed)") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = "Control accuracy against the precision setting",
         subtitle = sprintf(paste0(
           "Dashed line = the %d/%d gate. Best accuracy at precision = %s. Point size ",
           "is the number of controls the setting declines to call — precision is bought ",
           "with abstention, and the 'mixed' stratum is where it is paid"),
           min_correct, max(bprec$n, na.rm = TRUE), best_prec),
         x = "G4SP precision setting", y = "Fraction of controls correct") +
    theme_pub()
  save_plot(p_a, "control_accuracy_by_precision", "08_topology", fig_root,
            width = 9, height = 5)
} else {
  message("[STEP 3] No by-precision table; skipping")
}

# --- 4. Metrics ------------------------------------------------------------
mt <- metrics_table(
  list("n_controls", n_ctrl, "literature G4s with a structurally determined topology"),
  list("n_controls_correct", n_correct,
       sprintf("gate is calibration.min_controls_correct = %d; below it the topology layer is exploratory only", min_correct)),
  list("control_accuracy",
       if (is.finite(n_correct) && is.finite(n_ctrl) && n_ctrl > 0)
         sprintf("%.3f", n_correct / n_ctrl) else NA_character_,
       "fraction of controls reproduced at the configured precision"),
  list("gate_passed",
       if (is.finite(n_correct)) n_correct >= min_correct else NA,
       "TRUE means the topology calls are calibrated on canonical references"),
  list("configured_precision", as.character(cfg$g4sp$precision),
       "g4sp.precision; every topology number in this workflow is conditional on it"),
  list("best_precision_on_controls", best_prec,
       "the grid point with the highest control accuracy; if it differs from the configured value, the setting is worth revisiting"),
  list("parallel_fraction_span_SUPPL", if (is.finite(span)) sprintf("%.3f", span) else NA_character_,
       "how far the parallel fraction moves across the precision grid; > 0.25 means the composition is largely a threshold choice")
)
write_metrics(mt, tbl_path(cfg, "g4sp_calibration_metrics.csv"))

message("\n18c_calibration_plots.R done.")
