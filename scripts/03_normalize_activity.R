#!/usr/bin/env Rscript
# ============================================================================
# 03_normalize_activity.R   (system R)   --- Stage A ---
#
# Turn raw barcode counts into fragment-level activity, mirroring
# vansteensellab/PARM_preprocessing_pipeline scripts/normalize_counts.py:
#
#   rpm(col) = col / sum(col) * 1e6
#   ratio    = rpm(cell_Bn) / rpm(norm_col) + Q01
#   Q01      = 0.1 quantile of that replicate's NON-ZERO ratios     ("AUTO")
#   activity = mean over replicates of log2(ratio)                 -> Log2RPM
#
# The `norm_col >= threshold` filter is applied BEFORE any RPM is computed,
# because the column sums -- and therefore every RPM value -- depend on which
# rows survive. Doing it after would silently change every number.
#
# Both normalisation arms are computed. The default denominator is the pDNA sum,
# not iPCR, on the evidence set out in
# docs/decisions/normalization-denominator.md; the iPCR arm runs alongside so the
# choice is auditable rather than asserted.
#
# Inputs:   config counts.file, normalization.*
#           results/tables/schema.tsv          (rule 02, for the column contract)
# Outputs:  results/tables/activity_fragment.tsv.gz
#           results/tables/normalization_arm_comparison.csv
#           results/tables/normalization_metrics.csv
#           results/figures/02_activity/{activity_distribution,
#             normalization_arm_scatter,pseudocount_by_replicate}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2); library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/02_activity")
fig_root <- cfg$paths$figures %||% "results/figures"

counts_file <- cfg$counts$file
if (!file.exists(counts_file))
  stop("Count table not found: ", counts_file,
       "\nFetch it first: scripts/01_download_data.sh")
if (!file.exists(tbl_path(cfg, "schema.tsv")))
  stop("rule-02 output missing — run `probe_schema` first: ", tbl_path(cfg, "schema.tsv"))

nrm       <- cfg$normalization
norm_col  <- nrm$column
norm_thr  <- nrm$threshold %||% 10
pc_mode   <- nrm$pseudocount %||% "AUTO"
pc_q      <- as.numeric(nrm$pseudocount_quantile %||% 0.1)
cmp_col   <- nrm$comparison_column
cmp_thr   <- nrm$comparison_threshold %||% 1

# --- 1. Read ----------------------------------------------------------------
message("[STEP 1] Reading ", basename(counts_file))
header <- names(data.table::fread(counts_file, nrows = 0L))
reps   <- discover_replicates(header, cfg, strict = TRUE)
coord_cols <- intersect(c("chr", "start", "end", "strand"), header)
input_cols <- unique(c(cfg$counts$ipcr_column %||% "iPCR",
                       intersect(cfg$counts$pdna_columns %||% character(0), header),
                       cfg$counts$pdna_sum_column %||% "pDNA_T1_T2_sum"))
keep <- c(coord_cols, input_cols, unlist(reps, use.names = FALSE))
dt <- data.table::fread(counts_file, select = keep, showProgress = FALSE)
n_all <- nrow(dt)
message("  ", format(n_all, big.mark = ","), " fragments, ",
        length(keep), " columns")

# --- 2. Normalise, once per arm --------------------------------------------
# One function, called twice, so the two arms cannot drift apart.
normalise_arm <- function(dt, arm_col, arm_thr, label) {
  message(sprintf("[STEP 2/%s] filter %s >= %s", label, arm_col, arm_thr))
  keep_rows <- !is.na(dt[[arm_col]]) & dt[[arm_col]] >= arm_thr
  sub <- dt[keep_rows]
  message(sprintf("  retained %s of %s fragments (%.2f%%)",
                  format(nrow(sub), big.mark = ","), format(n_all, big.mark = ","),
                  100 * nrow(sub) / n_all))
  if (!nrow(sub))
    stop("The filter ", arm_col, " >= ", arm_thr, " retained no fragments.")

  norm_counts <- as.numeric(sub[[arm_col]])
  act <- list(); pcs <- list()
  for (cl in names(reps)) {
    rc <- lapply(reps[[cl]], function(cc) as.numeric(sub[[cc]]))
    names(rc) <- reps[[cl]]
    fa <- fragment_activity(rc, norm_counts, pseudocount = pc_mode, q = pc_q)
    act[[cl]] <- fa$activity
    pcs[[cl]] <- fa$pseudocounts
    message(sprintf("  %-8s n_rep = %d, pseudocount = %s, median activity = %.3f",
                    cl, length(rc),
                    paste(signif(fa$pseudocounts, 3), collapse = "/"),
                    stats::median(fa$activity, na.rm = TRUE)))
  }
  # n non-zero replicates per cell line: a per-fragment confidence measure and a
  # covariate. A fragment measured in one replicate only is not the same evidence
  # as one measured in both.
  nz <- list()
  for (cl in names(reps)) {
    m <- do.call(cbind, lapply(reps[[cl]], function(cc) as.numeric(sub[[cc]]) > 0))
    nz[[cl]] <- rowSums(m, na.rm = TRUE)
  }
  list(rows = keep_rows, sub = sub, activity = act, pseudocounts = pcs,
       n_nonzero = nz)
}

primary <- normalise_arm(dt, norm_col, norm_thr, label = "primary")

# --- 3. Assemble the output table -----------------------------------------
message("[STEP 3] Assembling activity_fragment.tsv.gz")
out <- primary$sub[, ..coord_cols]
out[, fragment_length := end - start]
# fragment_id is chr:start-end:strand. Strand is part of the identity because it
# is the CLONED ORIENTATION, not a coordinate detail: the same interval on the
# other strand is a different measurement of the same sequence, which is exactly
# what rule 27 exploits.
out[, fragment_id := sprintf("%s:%d-%d:%s", chr, start, end, strand)]
for (cc in input_cols) out[[cc]] <- primary$sub[[cc]]
for (cl in names(reps)) {
  out[[paste0("activity_", cl)]] <- primary$activity[[cl]]
  out[[paste0("n_nonzero_", cl)]] <- primary$n_nonzero[[cl]]
  # Raw replicate counts travel with the table: the QC rule needs them for the
  # replicate-correlation check and the models use them as covariates.
  for (cc in reps[[cl]]) out[[cc]] <- primary$sub[[cc]]
}
data.table::setcolorder(out, c("fragment_id", coord_cols, "fragment_length", input_cols))
data.table::fwrite(out, tbl_path(cfg, "activity_fragment.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "activity_fragment.tsv.gz"),
        " (", format(nrow(out), big.mark = ","), " fragments)")

# --- 4. The comparison arm -------------------------------------------------
# Not a sanity check on the code -- a check on the CHOICE. If the two
# denominators give near-identical activity, the choice does not matter and we
# can say so; if they diverge, the decision record has to carry the weight.
arm_rows <- list()
if (!is.null(cmp_col) && cmp_col %in% names(dt) && !identical(cmp_col, norm_col)) {
  message("[STEP 4] Comparison arm: ", cmp_col)
  secondary <- normalise_arm(dt, cmp_col, cmp_thr, label = "comparison")

  # Compare on the fragments both arms retained.
  id_of <- function(sub) sprintf("%s:%d-%d:%s", sub$chr, sub$start, sub$end, sub$strand)
  id_p <- id_of(primary$sub); id_s <- id_of(secondary$sub)
  common <- intersect(id_p, id_s)
  ip <- match(common, id_p); is_ <- match(common, id_s)
  message(sprintf("  %s fragments retained by both arms", format(length(common), big.mark = ",")))

  for (cl in names(reps)) {
    a <- primary$activity[[cl]][ip]
    b <- secondary$activity[[cl]][is_]
    ok <- is.finite(a) & is.finite(b)
    arm_rows[[length(arm_rows) + 1L]] <- data.frame(
      cell_line = cl,
      primary_column = norm_col, primary_threshold = norm_thr,
      comparison_column = cmp_col, comparison_threshold = cmp_thr,
      n_common = sum(ok),
      n_primary_only = length(setdiff(id_p, id_s)),
      n_comparison_only = length(setdiff(id_s, id_p)),
      pearson = safe_test(stats::cor(a[ok], b[ok], method = "pearson")),
      spearman = safe_test(stats::cor(a[ok], b[ok], method = "spearman")),
      median_diff = stats::median(a[ok] - b[ok], na.rm = TRUE),
      sd_diff = stats::sd(a[ok] - b[ok], na.rm = TRUE),
      stringsAsFactors = FALSE)
  }
  arm_cmp <- dplyr::bind_rows(arm_rows)
  print(arm_cmp)
  readr::write_csv(arm_cmp, tbl_path(cfg, "normalization_arm_comparison.csv"))

  # Figure: the scatter that makes the comparison legible.
  set.seed(cfg$negative_controls$seed %||% 2026)
  idx <- sample(seq_along(common), min(50000L, length(common)))
  sc <- dplyr::bind_rows(lapply(names(reps), function(cl) data.frame(
    cell_line = cl,
    primary = primary$activity[[cl]][ip][idx],
    comparison = secondary$activity[[cl]][is_][idx],
    stringsAsFactors = FALSE)))
  sc <- sc[is.finite(sc$primary) & is.finite(sc$comparison), , drop = FALSE]
  rr <- arm_cmp %>% dplyr::select(cell_line, spearman)
  sub_lab <- paste(sprintf("%s rho = %.3f", rr$cell_line, rr$spearman), collapse = "  |  ")
  p_arm <- ggplot(sc, aes(x = comparison, y = primary)) +
    geom_hex(bins = 60) +
    scale_fill_viridis_c(trans = "log10", name = "fragments") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
    facet_wrap(~cell_line) +
    labs(title = sprintf("Activity: %s vs %s as the normalisation denominator",
                         norm_col, cmp_col),
         subtitle = sub_lab,
         x = sprintf("log2 activity, normalised to %s", cmp_col),
         y = sprintf("log2 activity, normalised to %s", norm_col)) +
    theme_pub()
  save_plot(p_arm, "normalization_arm_scatter", "02_activity", fig_root,
            width = 12, height = 5)
} else {
  message("[STEP 4] No comparison arm configured (normalization.comparison_column).")
  readr::write_csv(
    data.frame(cell_line = character(0), primary_column = character(0),
               comparison_column = character(0), n_common = integer(0),
               pearson = numeric(0), spearman = numeric(0)),
    tbl_path(cfg, "normalization_arm_comparison.csv"))
}

# --- 5. Metrics ------------------------------------------------------------
message("[STEP 5] Metrics")
pc_long <- dplyr::bind_rows(lapply(names(primary$pseudocounts), function(cl)
  data.frame(cell_line = cl, replicate = names(primary$pseudocounts[[cl]]),
             pseudocount = as.numeric(primary$pseudocounts[[cl]]),
             stringsAsFactors = FALSE)))
readr::write_csv(pc_long, tbl_path(cfg, "normalization_pseudocounts.csv"))

metric_rows <- list(
  list("norm_column", norm_col, "normalisation denominator actually used"),
  list("norm_threshold", norm_thr, "minimum count in the normalisation column, applied before RPM"),
  list("pseudocount_mode", as.character(pc_mode),
       "AUTO = the 0.1 quantile of each replicate's non-zero ratios, as upstream"),
  list("n_fragments_input", n_all, "fragments in the deposited count table"),
  list("n_fragments_retained", nrow(out), "fragments surviving the normalisation filter"),
  list("frac_fragments_retained", signif(nrow(out) / n_all, 6),
       "retained fraction; a very low value means the wrong denominator is configured")
)
for (cl in names(reps)) {
  a <- primary$activity[[cl]]
  metric_rows <- c(metric_rows, list(
    list(sprintf("activity_median_%s", cl), signif(stats::median(a, na.rm = TRUE), 6),
         sprintf("median fragment activity (log2) in %s", cl)),
    list(sprintf("activity_sd_%s", cl), signif(stats::sd(a, na.rm = TRUE), 6),
         sprintf("sd of fragment activity in %s", cl)),
    list(sprintf("frac_both_replicates_%s", cl),
         signif(mean(primary$n_nonzero[[cl]] == length(reps[[cl]]), na.rm = TRUE), 6),
         sprintf("fraction of fragments with a non-zero count in every %s replicate", cl))))
}
if (length(arm_rows)) {
  arm_cmp <- dplyr::bind_rows(arm_rows)
  metric_rows <- c(metric_rows, list(
    list("arm_spearman_min", signif(min(arm_cmp$spearman, na.rm = TRUE), 6),
         sprintf("lowest across-cell-line Spearman between the %s and %s arms; near 1 means the denominator choice barely matters",
                 norm_col, cmp_col))))
}
write_metrics(do.call(metrics_table, metric_rows), tbl_path(cfg, "normalization_metrics.csv"))

# --- 6. Figures -----------------------------------------------------------
message("[STEP 6] Figures")
act_long <- dplyr::bind_rows(lapply(names(reps), function(cl) data.frame(
  cell_line = cl, activity = primary$activity[[cl]], stringsAsFactors = FALSE)))
act_long <- act_long[is.finite(act_long$activity), , drop = FALSE]
act_long$cell_line <- factor(act_long$cell_line, levels = cfg$cell_lines)

med_lab <- act_long %>% group_by(cell_line) %>%
  summarise(m = stats::median(activity), .groups = "drop")
p_act <- ggplot(act_long, aes(x = activity, colour = cell_line)) +
  geom_density(linewidth = 0.8) +
  scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg),
                      name = NULL, drop = FALSE) +
  labs(title = sprintf("Fragment activity, normalised to %s", norm_col),
       subtitle = paste(sprintf("median %s = %.2f", med_lab$cell_line, med_lab$m),
                        collapse = "  |  "),
       x = "log2 activity", y = "Density") +
  theme_pub()
save_plot(p_act, "activity_distribution", "02_activity", fig_root, width = 8, height = 5)

p_pc <- ggplot(pc_long, aes(x = replicate, y = pseudocount, fill = cell_line)) +
  geom_col() +
  scale_fill_manual(values = cell_palette(cfg), name = NULL) +
  labs(title = "Replicate-specific pseudocount",
       subtitle = "0.1 quantile of each replicate's non-zero cDNA/input ratios, as upstream",
       x = NULL, y = "Pseudocount") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_pc, "pseudocount_by_replicate", "02_activity", fig_root, width = 8, height = 5)

message("\n03_normalize_activity.R done.")
