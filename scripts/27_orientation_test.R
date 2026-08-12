#!/usr/bin/env Rscript
# ============================================================================
# 27_orientation_test.R   (system R)   --- Stage G ---
#
# The sharpest test of the strand hypothesis this dataset can support, and the one
# that motivated the project.
#
# THE DESIGN. The PARM library clones each captured fragment into the reporter in
# whichever orientation it happens to ligate, so some genomic intervals appear
# TWICE — once as `+` and once as `-`. Both copies contain the identical DNA
# sequence. What differs is the direction the reporter transcribes it in. So a G4
# on, say, the genomic plus strand sits on the NON-TEMPLATE strand in the
# plus-cloned copy and on the TEMPLATE strand in the minus-cloned copy.
#
# Everything a G4 effect could be confounded with is therefore held EXACTLY, not
# statistically, constant: sequence, GC, length, CpG, transcription-factor sites,
# the promoter it came from, and the plasmid backbone. The only thing that varies
# is which strand the G-runs are on relative to the polymerase. No covariate
# adjustment can achieve this and no other G4 dataset I am aware of offers it.
#
# THE STATISTIC. For each interval present in both orientations:
#     delta = activity(cloned +) - activity(cloned -)
# For a G4 on the genomic PLUS strand, delta = non-template minus template.
# For a G4 on the genomic MINUS strand the roles swap, so delta = template minus
# non-template. Multiplying delta by the G4's strand sign gives one signed
# quantity, `oriented_delta`, that means "non-template minus template" in every
# row and can be tested against zero directly.
#
# THE NULL IS BUILT INTO THE DESIGN. Intervals containing no G4 have no strand to
# orient by, so they are given a SEEDED RANDOM sign. Any orientation effect that is
# not about G4 strand — a promoter's own directionality, a backbone asymmetry, a
# cloning bias — appears in both arms equally and cancels in the comparison. That
# is what makes this a controlled test rather than a one-sample t-test.
#
# POWER IS THE RISK, NOT BIAS. Rule 02 counts the available both-orientation
# intervals up front (measured: 5,952 in this library). Requiring a G4 as well cuts
# that further. If the surviving n falls below orientation.min_pairs the test is
# DROPPED and said to be dropped — reporting it weakly would be worse than not
# reporting it, because a design this clean invites more weight than a small n can
# carry.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz   (rule 20)
# Outputs:  results/tables/orientation_tests.csv
#           results/tables/orientation_pairs.tsv.gz
#           results/figures/11_orientation/{oriented_delta,delta_by_g4_strand}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/11_orientation")
fig_root <- cfg$paths$figures %||% "results/figures"

ann_file <- tbl_path(cfg, "fragment_annotated.tsv.gz")
if (!file.exists(ann_file))
  stop("rule-20 output missing — run `annotate_fragments` first: ", ann_file)

cells     <- cfg$cell_lines
min_pairs <- as.integer(cfg$orientation$min_pairs %||% 200L)
seed      <- as.integer(cfg$negative_controls$seed %||% 2026L)

test_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

message("[STEP 1] Finding intervals cloned in both orientations")
ann <- data.table::fread(ann_file, showProgress = FALSE)
ann[, interval_id := sprintf("%s:%d-%d", chr, start, end)]

# One row per interval x promoter x cloned orientation. Pairing within promoter as
# well as within interval keeps position_relative_to_tss identical too.
key <- c("interval_id", "promoter_id")
n_or <- ann[, .(n_strands = length(unique(cloned_strand))), by = key]
both <- n_or[n_strands == 2L]
message(sprintf("  %s of %s interval-promoter units are present in BOTH orientations (%.2f%%)",
                format(nrow(both), big.mark = ","), format(nrow(n_or), big.mark = ","),
                100 * nrow(both) / nrow(n_or)))

if (!nrow(both)) {
  warning(paste0(
    "No genomic interval appears in both cloned orientations, so the orientation ",
    "test cannot be run at all. This is the design's strongest control and its ",
    "absence should be stated in the README rather than passed over."), call. = FALSE)
  readr::write_csv(data.frame(), tbl_path(cfg, "orientation_tests.csv"))
  data.table::fwrite(data.frame(), tbl_path(cfg, "orientation_pairs.tsv.gz"), sep = "\t")
  quit(status = 0)
}

d <- ann[both, on = key]

# --- 1. Which strand are the interval's G4s on? --------------------------
# The classification is a property of the SEQUENCE, so it must be identical in the
# two clones. n_g4_template_reporter and n_g4_nontemplate_reporter are already
# expressed relative to the cloned orientation, so the count on the genomic plus
# strand is the template count when the clone is minus and the non-template count
# when it is plus. Deriving it this way rather than re-overlapping guarantees the
# two copies agree by construction.
d[, n_g4_plus := data.table::fifelse(cloned_strand == "+",
                                     n_g4_nontemplate_reporter, n_g4_template_reporter)]
d[, n_g4_minus := data.table::fifelse(cloned_strand == "+",
                                      n_g4_template_reporter, n_g4_nontemplate_reporter)]

iv <- d[, .(n_g4_plus = max(n_g4_plus), n_g4_minus = max(n_g4_minus),
            n_g4_plus_min = min(n_g4_plus), n_g4_minus_min = min(n_g4_minus),
            gc_content = mean(gc_content, na.rm = TRUE),
            fragment_length = mean(fragment_length),
            promoter_strand = promoter_strand[1]), by = key]

# The two clones of one interval must see the same motifs. If they do not, the
# strand bookkeeping in rule 20 is wrong and this whole test is meaningless.
bad <- iv[n_g4_plus != n_g4_plus_min | n_g4_minus != n_g4_minus_min]
if (nrow(bad))
  stop(sprintf(paste0(
    "%d interval-promoter units disagree between their two clones about how many G4s ",
    "they contain on each genomic strand. The two copies are the SAME DNA, so this ",
    "cannot happen unless the reporter-frame strand classification in rule 20 is ",
    "wrong. The orientation test is not run."), nrow(bad)))
iv[, c("n_g4_plus_min", "n_g4_minus_min") := NULL]

iv[, g4_strand_class := data.table::fcase(
  n_g4_plus == 0 & n_g4_minus == 0, "no_g4",
  n_g4_plus > 0 & n_g4_minus == 0, "g4_on_plus",
  n_g4_plus == 0 & n_g4_minus > 0, "g4_on_minus",
  default = "g4_on_both")]
print(table(iv$g4_strand_class))

# Intervals with G4s on both strands cannot be oriented — flipping the clone swaps
# a template G4 for a non-template one in both directions at once — so they are
# excluded from the signed test and reported separately.
set.seed(seed)
iv[, orient_sign := data.table::fcase(
  g4_strand_class == "g4_on_plus", 1,
  g4_strand_class == "g4_on_minus", -1,
  g4_strand_class == "no_g4", sample(c(-1, 1), .N, replace = TRUE),
  default = NA_real_)]

# --- 2. delta per cell line ------------------------------------------------
message("[STEP 2] Orientation deltas")
pair_rows <- list()
for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(d)) next
  w <- data.table::dcast(d[is.finite(get(acol))], interval_id + promoter_id ~ cloned_strand,
                         value.var = acol, fun.aggregate = mean)
  if (!all(c("+", "-") %in% names(w))) next
  data.table::setnames(w, c("+", "-"), c("act_plus", "act_minus"))
  w <- w[is.finite(act_plus) & is.finite(act_minus)]
  w <- merge(w, iv, by = key)
  w[, delta := act_plus - act_minus]
  w[, oriented_delta := delta * orient_sign]
  w[, cell_line := cl]
  pair_rows[[cl]] <- w

  n_or_g4 <- sum(w$g4_strand_class %in% c("g4_on_plus", "g4_on_minus"))
  message(sprintf("  %-6s %s paired intervals, %s of them with a single-strand G4",
                  cl, format(nrow(w), big.mark = ","), format(n_or_g4, big.mark = ",")))

  if (n_or_g4 < min_pairs) {
    warning(sprintf(paste0(
      "Only %d interval-promoter units in %s carry a G4 on exactly one strand AND are ",
      "present in both cloned orientations, below the %d required by ",
      "orientation.min_pairs. The orientation test is DROPPED for this cell line ",
      "rather than reported weakly: the design is clean enough to invite more weight ",
      "than this n can carry, and an underpowered null here would be read as evidence ",
      "of no strand effect when it is evidence of nothing. Say so in the README ",
      "Limitations."), n_or_g4, cl, min_pairs), call. = FALSE)
    add_row(test = "oriented_delta_vs_zero", cell_line = cl, stratum = "single_strand_g4",
            n = n_or_g4, effect_size = NA_real_,
            effect_label = "DROPPED: below orientation.min_pairs",
            cohens_dz = NA_real_, conf_low = NA_real_, conf_high = NA_real_,
            p_value = NA_real_)
    next
  }

  # The test: is non-template minus template different from zero?
  x <- w[g4_strand_class %in% c("g4_on_plus", "g4_on_minus"), oriented_delta]
  wt <- safe_test(stats::wilcox.test(x, mu = 0, conf.int = TRUE), NULL)
  tt <- safe_test(stats::t.test(x, mu = 0), NULL)
  add_row(test = "oriented_delta_vs_zero", cell_line = cl, stratum = "single_strand_g4",
          n = length(x), effect_size = stats::median(x),
          effect_label = "median (non-template minus template) activity, same sequence (log2)",
          cohens_dz = cohens_dz(x),
          conf_low = if (is.null(tt)) NA_real_ else tt$conf.int[1],
          conf_high = if (is.null(tt)) NA_real_ else tt$conf.int[2],
          p_value = if (is.null(wt)) NA_real_ else wt$p.value)
  message(sprintf("    oriented delta: median %+.4f log2, dz = %+.3f, n = %s",
                  stats::median(x), cohens_dz(x), format(length(x), big.mark = ",")))

  # The matched null: the same statistic on intervals with no G4, whose signs are
  # random. Any orientation asymmetry that is not about G4 strand lands here.
  xn <- w[g4_strand_class == "no_g4", oriented_delta]
  if (length(xn) >= min_pairs) {
    wn <- safe_test(stats::wilcox.test(xn, mu = 0, conf.int = TRUE), NULL)
    add_row(test = "oriented_delta_vs_zero", cell_line = cl, stratum = "no_g4_random_sign",
            n = length(xn), effect_size = stats::median(xn),
            effect_label = "the matched null — same statistic, random signs, no G4 (log2)",
            cohens_dz = cohens_dz(xn),
            conf_low = NA_real_, conf_high = NA_real_,
            p_value = if (is.null(wn)) NA_real_ else wn$p.value)
    # G4 arm against the null arm directly.
    wc <- safe_test(stats::wilcox.test(x, xn), NULL)
    add_row(test = "g4_vs_no_g4_orientation", cell_line = cl, stratum = "single_strand_g4_vs_null",
            n = length(x), effect_size = stats::median(x) - stats::median(xn),
            effect_label = "median oriented delta, G4 intervals minus G4-free intervals (log2)",
            cohens_dz = NA_real_, conf_low = NA_real_, conf_high = NA_real_,
            p_value = if (is.null(wc)) NA_real_ else wc$p.value)
    message(sprintf("    matched null:   median %+.4f log2 over %s G4-free intervals",
                    stats::median(xn), format(length(xn), big.mark = ",")))
  }

  # Unsigned deltas by class. Under the hypothesis, g4_on_plus and g4_on_minus
  # should have OPPOSITE-signed deltas; this shows it without the sign trick, so a
  # reader who distrusts the orientation algebra can check it directly.
  for (gc_cls in c("g4_on_plus", "g4_on_minus", "no_g4", "g4_on_both")) {
    xx <- w[g4_strand_class == gc_cls, delta]
    if (length(xx) < 20) next
    ww <- safe_test(stats::wilcox.test(xx, mu = 0), NULL)
    add_row(test = "raw_delta_by_g4_strand", cell_line = cl, stratum = gc_cls,
            n = length(xx), effect_size = stats::median(xx),
            effect_label = "median activity(cloned +) - activity(cloned -), unsigned (log2)",
            cohens_dz = cohens_dz(xx), conf_low = NA_real_, conf_high = NA_real_,
            p_value = if (is.null(ww)) NA_real_ else ww$p.value)
  }
}

pairs_dt <- data.table::rbindlist(pair_rows, fill = TRUE)
data.table::fwrite(pairs_dt, tbl_path(cfg, "orientation_pairs.tsv.gz"), sep = "\t")
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "orientation_tests.csv"))

# --- 3. Figures ------------------------------------------------------------
message("[STEP 3] Figures")
if (nrow(pairs_dt)) {
  pd <- pairs_dt[g4_strand_class %in% c("g4_on_plus", "g4_on_minus", "no_g4")]
  pd[, arm := data.table::fifelse(g4_strand_class == "no_g4",
                                  "No G4 (random sign — the matched null)",
                                  "Single-strand G4 (oriented)")]
  pd[, cell_line := factor(cell_line, levels = cells)]
  lab <- tests[tests$test == "oriented_delta_vs_zero" &
                 tests$stratum == "single_strand_g4" & is.finite(tests$effect_size), ]
  sub <- if (nrow(lab))
    paste(sprintf("%s: median %+.3f (n = %s)", lab$cell_line, lab$effect_size,
                  format(lab$n, big.mark = ",")), collapse = "   |   ") else
    "No cell line reached orientation.min_pairs — the test was dropped, see the log"

  p_o <- ggplot(pd, aes(x = oriented_delta, colour = arm)) +
    geom_density(linewidth = 0.85) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    facet_wrap(~cell_line) +
    scale_colour_manual(values = c("grey60", "#D95F02"), name = NULL) +
    coord_cartesian(xlim = stats::quantile(pd$oriented_delta, c(0.01, 0.99), na.rm = TRUE)) +
    labs(title = "The same DNA, cloned both ways: is a G4 worth more on the non-template strand?",
         subtitle = paste0("Positive = higher activity with the G4 on the non-template strand. ",
                           "Sequence, GC, length and promoter are identical between the two ",
                           "copies. ", sub),
         x = "Non-template minus template activity (log2)", y = "Density") +
    theme_pub()
  save_plot(p_o, "oriented_delta", "11_orientation", fig_root, width = 12, height = 5)

  pb <- pairs_dt[g4_strand_class != "g4_on_both"]
  pb[, g4_strand_class := factor(g4_strand_class,
                                 levels = c("no_g4", "g4_on_plus", "g4_on_minus"),
                                 labels = c("No G4", "G4 on the plus strand",
                                            "G4 on the minus strand"))]
  pb[, cell_line := factor(cell_line, levels = cells)]
  p_r <- ggplot(pb[!is.na(g4_strand_class)], aes(x = g4_strand_class, y = delta,
                                                 fill = g4_strand_class)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    geom_boxplot(outlier.shape = NA) +
    facet_wrap(~cell_line) +
    scale_fill_manual(values = c("grey70", "#1B9E77", "#D95F02"), guide = "none") +
    coord_cartesian(ylim = stats::quantile(pb$delta, c(0.02, 0.98), na.rm = TRUE)) +
    labs(title = "Unsigned orientation delta by which strand the G4 is on",
         subtitle = paste0("activity(cloned +) minus activity(cloned -), with no sign ",
                           "correction applied. If the strand matters these two G4 boxes ",
                           "should sit on OPPOSITE sides of zero and the no-G4 box between ",
                           "them — the same claim as the figure above, without the algebra"),
         x = NULL, y = "activity(cloned +) - activity(cloned -), log2") +
    theme_pub()
  save_plot(p_r, "delta_by_g4_strand", "11_orientation", fig_root, width = 12, height = 5)
}

message("\n27_orientation_test.R done.")
