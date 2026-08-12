#!/usr/bin/env Rscript
# ============================================================================
# 06_activity_qc.R   (system R)   --- Stage A ---
#
# The positive control for the whole of Stage A. The source study reports that
# replicates correlate at Pearson > 0.9 at promoter level; reproducing that from
# raw counts is the evidence that our normalisation, our promoter assignment and
# our activity ladder are all right. If this fails, nothing downstream is worth
# interpreting, so it fails LOUDLY -- with the measured number in the figure
# title, not only in the log.
#
# Also reports the cross-cell-line activity correlation, which sets expectations
# for rule 26: G4 effects are required to replicate across cell lines, and that
# demand only makes sense once we know how similar the cell lines are to begin
# with.
#
# Inputs:   results/tables/activity_fragment.tsv.gz    (rule 03)
#           results/tables/fragment_promoter_map.tsv.gz, promoter_activity.tsv.gz (rule 05)
# Outputs:  results/tables/activity_qc_metrics.csv
#           results/tables/replicate_correlations.csv
#           results/figures/01_qc/{replicate_correlation_fragment,
#             replicate_correlation_promoter,cross_cell_activity}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/01_qc")
fig_root <- cfg$paths$figures %||% "results/figures"

frag_file <- tbl_path(cfg, "activity_fragment.tsv.gz")
map_file  <- tbl_path(cfg, "fragment_promoter_map.tsv.gz")
pact_file <- tbl_path(cfg, "promoter_activity.tsv.gz")
for (f in c(frag_file, map_file, pact_file))
  if (!file.exists(f)) stop("Upstream output missing — run rules 03 and 05 first: ", f)

cells <- cfg$cell_lines
norm_col <- cfg$normalization$column
ipcr_col <- cfg$counts$ipcr_column %||% "iPCR"
PROMOTER_PEARSON_TARGET <- 0.9   # the source study's stated value

# --- 1. Read ---------------------------------------------------------------
message("[STEP 1] Reading")
frag <- data.table::fread(frag_file, showProgress = FALSE)
pmap <- data.table::fread(map_file, showProgress = FALSE)
pact <- data.table::fread(pact_file, showProgress = FALSE)
message(sprintf("  %s fragments, %s pairs, %s promoters",
                format(nrow(frag), big.mark = ","), format(nrow(pmap), big.mark = ","),
                format(nrow(pact), big.mark = ",")))

reps <- discover_replicates(names(frag), cfg, strict = TRUE)

# --- 2. Replicate correlation ---------------------------------------------
# Computed on the per-replicate log2 ratio, which is what "replicate correlation"
# means for this assay -- not on raw counts, which would be dominated by library
# depth. The per-replicate ratio is recomputed here from the counts that travel
# with the activity table, so this rule genuinely re-derives it rather than
# reading a number rule 03 already decided.
message("[STEP 2] Replicate correlation")
pc_mode <- cfg$normalization$pseudocount %||% "AUTO"
pc_q    <- as.numeric(cfg$normalization$pseudocount_quantile %||% 0.1)
norm_counts <- as.numeric(frag[[norm_col]])

rep_logratio <- list()
for (cl in cells) for (cc in reps[[cl]]) {
  rep_logratio[[cc]] <- normalize_replicate(as.numeric(frag[[cc]]), norm_counts,
                                            pseudocount = pc_mode, q = pc_q)
}

cor_rows <- list()
for (cl in cells) {
  rr <- reps[[cl]]
  if (length(rr) < 2) next
  combn(seq_along(rr), 2, simplify = FALSE) |> lapply(function(ij) {
    a <- rep_logratio[[rr[ij[1]]]]; b <- rep_logratio[[rr[ij[2]]]]
    ok <- is.finite(a) & is.finite(b)
    # Promoter level: average each replicate's fragment values within a promoter,
    # then correlate. This is the level the study quotes.
    pa <- data.table::data.table(promoter_id = pmap$promoter_id,
                                 a = a[match(pmap$fragment_id, frag$fragment_id)],
                                 b = b[match(pmap$fragment_id, frag$fragment_id)])
    pagg <- pa[, .(a = mean(a, na.rm = TRUE), b = mean(b, na.rm = TRUE)), by = promoter_id]
    pagg <- pagg[is.finite(a) & is.finite(b)]
    cor_rows[[length(cor_rows) + 1L]] <<- data.frame(
      cell_line = cl, rep_a = rr[ij[1]], rep_b = rr[ij[2]],
      level = "fragment", n = sum(ok),
      pearson = safe_test(stats::cor(a[ok], b[ok], method = "pearson")),
      spearman = safe_test(stats::cor(a[ok], b[ok], method = "spearman")),
      stringsAsFactors = FALSE)
    cor_rows[[length(cor_rows) + 1L]] <<- data.frame(
      cell_line = cl, rep_a = rr[ij[1]], rep_b = rr[ij[2]],
      level = "promoter", n = nrow(pagg),
      pearson = safe_test(stats::cor(pagg$a, pagg$b, method = "pearson")),
      spearman = safe_test(stats::cor(pagg$a, pagg$b, method = "spearman")),
      stringsAsFactors = FALSE)
    invisible(NULL)
  })
}
cors <- dplyr::bind_rows(cor_rows)
print(cors)
readr::write_csv(cors, tbl_path(cfg, "replicate_correlations.csv"))

prom_cors <- cors[cors$level == "promoter", , drop = FALSE]
worst <- if (nrow(prom_cors)) min(prom_cors$pearson, na.rm = TRUE) else NA_real_

# Soft gate. This is the load-bearing positive control for Stage A, so a failure
# has to reach the reader: a paragraph naming the readings and the remedy, and the
# number goes into the figure subtitle as well.
if (is.finite(worst) && worst < PROMOTER_PEARSON_TARGET)
  warning(sprintf(paste0(
    "Promoter-level replicate Pearson is %.3f at worst, below the %.1f the source ",
    "study reports. Stage A is the foundation for every G4 result downstream, so ",
    "do NOT present those results without resolving this. Things to check, in ",
    "order: (a) normalization.column -- the wrong denominator degrades replicate ",
    "agreement; (b) normalization.threshold -- too low admits fragments measured ",
    "from almost no plasmid; (c) that the replicate columns discovered in ",
    "results/tables/schema.tsv are the biological replicates you intend and not a ",
    "treatment arm."), worst, PROMOTER_PEARSON_TARGET), call. = FALSE)

# --- 3. Cross-cell-line correlation ---------------------------------------
message("[STEP 3] Cross-cell-line activity correlation")
cc_rows <- list()
pairs <- if (length(cells) >= 2) combn(cells, 2, simplify = FALSE) else list()
for (pr_ in pairs) {
  for (lvl in c("fragment", "promoter")) {
    if (lvl == "fragment") {
      a <- frag[[paste0("activity_", pr_[1])]]; b <- frag[[paste0("activity_", pr_[2])]]
    } else {
      a <- pact[[paste0("promoter_activity_", pr_[1])]]
      b <- pact[[paste0("promoter_activity_", pr_[2])]]
    }
    ok <- is.finite(a) & is.finite(b)
    cc_rows[[length(cc_rows) + 1L]] <- data.frame(
      cell_a = pr_[1], cell_b = pr_[2], level = lvl, n = sum(ok),
      pearson = safe_test(stats::cor(a[ok], b[ok], method = "pearson")),
      spearman = safe_test(stats::cor(a[ok], b[ok], method = "spearman")),
      stringsAsFactors = FALSE)
  }
}
ccor <- dplyr::bind_rows(cc_rows)
if (nrow(ccor)) print(ccor)
readr::write_csv(ccor, tbl_path(cfg, "cross_cell_activity_correlation.csv"))

# --- 4. Metrics -----------------------------------------------------------
message("[STEP 4] Metrics")
metric_rows <- list(
  list("promoter_replicate_pearson_min", if (is.finite(worst)) signif(worst, 6) else NA,
       sprintf("worst promoter-level replicate Pearson across cell lines; the source study reports > %.1f. This is the load-bearing positive control for Stage A",
               PROMOTER_PEARSON_TARGET)),
  list("promoter_replicate_pearson_target", PROMOTER_PEARSON_TARGET,
       "the value the source study reports"),
  list("promoter_replicate_pearson_pass",
       is.finite(worst) && worst >= PROMOTER_PEARSON_TARGET,
       "whether the positive control passes")
)
for (cl in cells) {
  r <- prom_cors[prom_cors$cell_line == cl, , drop = FALSE]
  f <- cors[cors$level == "fragment" & cors$cell_line == cl, , drop = FALSE]
  metric_rows <- c(metric_rows, list(
    list(sprintf("promoter_replicate_pearson_%s", cl),
         if (nrow(r)) signif(min(r$pearson, na.rm = TRUE), 6) else NA,
         sprintf("promoter-level replicate Pearson in %s", cl)),
    list(sprintf("fragment_replicate_pearson_%s_SUPPL", cl),
         if (nrow(f)) signif(min(f$pearson, na.rm = TRUE), 6) else NA,
         sprintf("fragment-level replicate Pearson in %s; expected lower than promoter level because a single fragment is a much noisier measurement", cl))))
}
if (nrow(ccor)) {
  pp <- ccor[ccor$level == "promoter", , drop = FALSE]
  metric_rows <- c(metric_rows, list(
    list("cross_cell_promoter_pearson_median", signif(stats::median(pp$pearson, na.rm = TRUE), 6),
         "median promoter-activity Pearson between cell lines. Rule 26 asks G4 effects to replicate across lines; this says how similar the lines are to begin with")))
}
write_metrics(do.call(metrics_table, metric_rows), tbl_path(cfg, "activity_qc_metrics.csv"))

# --- 5. Figures ----------------------------------------------------------
message("[STEP 5] Figures")
set.seed(cfg$negative_controls$seed %||% 2026)

# Fragment level: one panel per cell line, first two replicates.
fr_list <- lapply(cells, function(cl) {
  rr <- reps[[cl]]
  if (length(rr) < 2) return(NULL)
  a <- rep_logratio[[rr[1]]]; b <- rep_logratio[[rr[2]]]
  ok <- which(is.finite(a) & is.finite(b))
  idx <- sample(ok, min(1e5L, length(ok)))
  data.frame(cell_line = cl, a = a[idx], b = b[idx],
             rep_a = rr[1], rep_b = rr[2], stringsAsFactors = FALSE)
})
fr <- dplyr::bind_rows(fr_list)
if (nrow(fr)) {
  fr$cell_line <- factor(fr$cell_line, levels = cells)
  flab <- cors[cors$level == "fragment", ] %>% group_by(cell_line) %>%
    summarise(r = min(pearson, na.rm = TRUE), .groups = "drop")
  p_fr <- ggplot(fr, aes(x = a, y = b)) +
    geom_hex(bins = 70) +
    scale_fill_viridis_c(trans = "log10", name = "fragments") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
    facet_wrap(~cell_line) +
    labs(title = "Fragment-level replicate agreement",
         subtitle = paste0("Pearson: ",
                           paste(sprintf("%s %.3f", flab$cell_line, flab$r), collapse = "  |  "),
                           " — lower than promoter level by design; a single fragment is a noisy measurement"),
         x = "Replicate 1 (log2 ratio)", y = "Replicate 2 (log2 ratio)") +
    theme_pub()
  save_plot(p_fr, "replicate_correlation_fragment", "01_qc", fig_root, width = 12, height = 5)
}

# Promoter level: the panel the soft gate is about.
pr_list <- lapply(cells, function(cl) {
  rr <- reps[[cl]]
  if (length(rr) < 2) return(NULL)
  a <- rep_logratio[[rr[1]]][match(pmap$fragment_id, frag$fragment_id)]
  b <- rep_logratio[[rr[2]]][match(pmap$fragment_id, frag$fragment_id)]
  dt <- data.table::data.table(promoter_id = pmap$promoter_id, a = a, b = b)
  ag <- dt[, .(a = mean(a, na.rm = TRUE), b = mean(b, na.rm = TRUE)), by = promoter_id]
  ag <- ag[is.finite(a) & is.finite(b)]
  data.frame(cell_line = cl, a = ag$a, b = ag$b, stringsAsFactors = FALSE)
})
prf <- dplyr::bind_rows(pr_list)
if (nrow(prf)) {
  prf$cell_line <- factor(prf$cell_line, levels = cells)
  plab <- prom_cors %>% group_by(cell_line) %>%
    summarise(r = min(pearson, na.rm = TRUE), .groups = "drop")
  p_pr <- ggplot(prf, aes(x = a, y = b)) +
    geom_hex(bins = 70) +
    scale_fill_viridis_c(trans = "log10", name = "promoters") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
    facet_wrap(~cell_line) +
    labs(title = sprintf("Promoter-level replicate agreement (worst Pearson = %.3f)",
                         if (is.finite(worst)) worst else NA_real_),
         subtitle = if (is.finite(worst) && worst < PROMOTER_PEARSON_TARGET)
           sprintf("BELOW the %.1f the source study reports. See activity_qc_metrics.csv and README Limitations.",
                   PROMOTER_PEARSON_TARGET)
         else sprintf("Pearson: %s  (source study reports > %.1f)",
                      paste(sprintf("%s %.3f", plab$cell_line, plab$r), collapse = "  |  "),
                      PROMOTER_PEARSON_TARGET),
         x = "Replicate 1 (mean log2 ratio)", y = "Replicate 2 (mean log2 ratio)") +
    theme_pub()
  save_plot(p_pr, "replicate_correlation_promoter", "01_qc", fig_root, width = 12, height = 5)
}

if (nrow(ccor)) {
  pp <- ccor[ccor$level == "promoter", , drop = FALSE]
  pp$pair <- sprintf("%s vs %s", pp$cell_a, pp$cell_b)
  p_cc <- ggplot(pp, aes(x = reorder(pair, pearson), y = pearson)) +
    geom_col(fill = "grey35") +
    geom_text(aes(label = sprintf("%.3f", pearson)), hjust = -0.15, size = 3.2) +
    coord_flip(ylim = c(0, 1)) +
    labs(title = "Promoter activity: agreement between cell lines",
         subtitle = "Rule 26 requires G4 effects to replicate across lines; this is the baseline similarity",
         x = NULL, y = "Pearson r") +
    theme_pub()
  save_plot(p_cc, "cross_cell_activity", "01_qc", fig_root, width = 8, height = 4)
}

message("\n06_activity_qc.R done.")
