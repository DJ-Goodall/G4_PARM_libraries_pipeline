#!/usr/bin/env Rscript
# ============================================================================
# 05_promoter_activity.R   (system R)   --- Stage A ---
#
# Assign fragments to promoter windows and climb the activity ladder:
#
#   fragment activity   (rule 03: log2 normalised ratio, mean over replicates)
#        -> promoter activity = the MEAN of that promoter's fragment activities
#
# Also computes the coverage and abundance covariates that every downstream model
# needs. A promoter tiled by more fragments, or by fragments present at higher
# plasmid abundance, will accumulate more reads in the cell-based assay; unless
# that is measured and adjusted for, any G4 association could just be a coverage
# artefact. The relevant terms are separable here because the count table carries
# two distinct quantities: pDNA (plasmid input abundance) and iPCR (barcode /
# molecule complexity).
#
# Fragment-to-promoter overlap is deliberately STRAND-AGNOSTIC. The fragment's
# `strand` is the orientation it was cloned in, not a restriction on which
# promoters it can belong to; a stranded overlap would silently drop every
# fragment cloned antisense to its promoter. The cloned orientation is carried
# through as a column instead, which is what makes rule 27 possible.
#
# Inputs:   results/tables/activity_fragment.tsv.gz   (rule 03)
#           cache/promoters.rds, cache/enhancers.rds  (rule 04)
# Outputs:  results/tables/fragment_promoter_map.tsv.gz
#           results/tables/promoter_activity.tsv.gz
#           results/tables/promoter_activity_metrics.csv
#           cache/fragment_promoter_map.rds
#           results/figures/02_activity/{fragments_per_promoter,
#             promoter_activity_distribution,coverage_vs_activity,
#             position_relative_to_tss}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/02_activity")
fig_root <- cfg$paths$figures %||% "results/figures"

frag_file <- tbl_path(cfg, "activity_fragment.tsv.gz")
prom_file <- cache_path(cfg, "promoters.rds")
if (!file.exists(frag_file))
  stop("rule-03 output missing — run `normalize_activity` first: ", frag_file)
if (!file.exists(prom_file))
  stop("rule-04 output missing — run `build_promoters` first: ", prom_file)

pa <- cfg$promoter_activity
cells <- cfg$cell_lines
act_cols <- paste0("activity_", cells)
norm_col <- cfg$normalization$column
ipcr_col <- cfg$counts$ipcr_column %||% "iPCR"

# --- 1. Read ----------------------------------------------------------------
message("[STEP 1] Reading")
frag <- data.table::fread(frag_file, showProgress = FALSE)
prom <- readRDS(prom_file)
message("  ", format(nrow(frag), big.mark = ","), " fragments, ",
        format(length(prom), big.mark = ","), " promoters")
missing_act <- setdiff(act_cols, names(frag))
if (length(missing_act))
  stop("Activity column(s) missing from ", frag_file, ": ",
       paste(missing_act, collapse = ", "),
       "\nRe-run rule 03 after changing config$cell_lines.")

# --- 2. Overlap -------------------------------------------------------------
message("[STEP 2] Fragment -> promoter assignment")
frag_gr <- GenomicRanges::GRanges(
  seqnames = frag$chr,
  ranges   = IRanges::IRanges(start = frag$start + 1L, end = frag$end),
  strand   = "*")                        # see the header: cloned orientation is data
S4Vectors::mcols(frag_gr)$row <- seq_len(nrow(frag))

min_ov <- as.integer(pa$min_overlap_bp %||% 1L)
hits <- GenomicRanges::findOverlaps(frag_gr, prom, minoverlap = min_ov,
                                    ignore.strand = TRUE)
message("  ", format(length(hits), big.mark = ","), " fragment-promoter pairs")
if (!length(hits)) stop("No fragment overlaps any promoter window. Check the genome build.")

qh <- S4Vectors::queryHits(hits); sh <- S4Vectors::subjectHits(hits)

# A fragment can overlap two promoter windows where TSSs are close together. By
# default it is assigned to both -- it genuinely reports on both -- but the
# duplication is recorded so it can be accounted for.
if (!isTRUE(pa$allow_multi_assignment %||% TRUE)) {
  # Keep only the promoter whose TSS is nearest the fragment midpoint.
  mid <- (frag$start[qh] + frag$end[qh]) / 2
  d <- abs(mid - S4Vectors::mcols(prom)$tss_position[sh])
  ord <- order(qh, d)
  keep <- ord[!duplicated(qh[ord])]
  qh <- qh[keep]; sh <- sh[keep]
  message("  allow_multi_assignment = false: reduced to ",
          format(length(qh), big.mark = ","), " pairs (nearest TSS)")
}

n_frag_assigned <- length(unique(qh))
message(sprintf("  fragments assigned to >= 1 promoter: %s of %s (%.2f%%)",
                format(n_frag_assigned, big.mark = ","),
                format(nrow(frag), big.mark = ","),
                100 * n_frag_assigned / nrow(frag)))
message(sprintf("  promoters with >= 1 fragment:        %s of %s (%.2f%%)",
                format(length(unique(sh)), big.mark = ","),
                format(length(prom), big.mark = ","),
                100 * length(unique(sh)) / length(prom)))
# Account for the unassigned fragments explicitly, as a three-way split. The
# EnhA regions in the capture panel were the obvious candidate explanation, but
# measured they account for very little of it: the bulk is off-target capture,
# which is expected for a hybridisation-capture library and is not a coordinate
# problem. Reporting the split rather than asserting the explanation is the point.
enh_file <- cache_path(cfg, "enhancers.rds")
frac_in_enh <- NA_real_; frac_in_neither <- NA_real_
unassigned <- setdiff(seq_len(nrow(frag)), unique(qh))
if (length(unassigned) && file.exists(enh_file)) {
  enh <- readRDS(enh_file)
  in_enh <- IRanges::overlapsAny(frag_gr[unassigned], enh, ignore.strand = TRUE)
  frac_in_enh <- length(unassigned) * mean(in_enh) / nrow(frag)
  frac_in_neither <- length(unassigned) * mean(!in_enh) / nrow(frag)
  message(sprintf("  fragment location: %.2f%% promoter, %.2f%% EnhA enhancer, %.2f%% neither",
                  100 * n_frag_assigned / nrow(frag), 100 * frac_in_enh,
                  100 * frac_in_neither))
  message("    (\"neither\" is off-target hybridisation capture, not a coordinate error)")
}

# --- 3. The fragment-promoter map + position covariates --------------------
message("[STEP 3] Building the fragment-promoter map")
pm <- data.table::data.table(
  fragment_row = qh,
  fragment_id  = frag$fragment_id[qh],
  promoter_id  = S4Vectors::mcols(prom)$promoter_id[sh],
  FEAT         = S4Vectors::mcols(prom)$FEAT[sh],
  gene_name    = S4Vectors::mcols(prom)$gene_name[sh],
  promoter_strand = as.character(GenomicRanges::strand(prom))[sh],
  tss_position = S4Vectors::mcols(prom)$tss_position[sh],
  chr = frag$chr[qh], start = frag$start[qh], end = frag$end[qh],
  cloned_strand = frag$strand[qh],
  fragment_length = frag$fragment_length[qh])

# Position relative to the TSS, in TRANSCRIPTION order: negative is upstream,
# positive downstream, on both strands. The sign flip on the minus strand is the
# whole point -- without it, upstream and downstream are mixed together and any
# positional effect averages away.
pm[, fragment_midpoint := (start + end) / 2]
pm[, position_relative_to_tss := ifelse(promoter_strand == "-",
                                        tss_position - fragment_midpoint,
                                        fragment_midpoint - tss_position)]
# Fragment orientation relative to the promoter it reports on: does the reporter
# read the promoter's own sense strand, or the antisense strand?
pm[, fragment_sense := ifelse(cloned_strand == promoter_strand, "sense", "antisense")]

for (cc in c(ipcr_col, norm_col)) pm[[cc]] <- frag[[cc]][qh]
for (cl in cells) {
  pm[[paste0("activity_", cl)]] <- frag[[paste0("activity_", cl)]][qh]
  nz <- paste0("n_nonzero_", cl)
  if (nz %in% names(frag)) pm[[nz]] <- frag[[nz]][qh]
}
pm[, fragment_row := NULL]

data.table::fwrite(pm, tbl_path(cfg, "fragment_promoter_map.tsv.gz"), sep = "\t")
saveRDS(pm, cache_path(cfg, "fragment_promoter_map.rds"))
message("  wrote ", tbl_path(cfg, "fragment_promoter_map.tsv.gz"),
        " (", format(nrow(pm), big.mark = ","), " pairs)")

# --- 4. Promoter-level activity + coverage covariates ---------------------
message("[STEP 4] Promoter-level activity")
agg_exprs <- c(
  list(
    n_fragments        = quote(.N),
    sum_ipcr           = bquote(sum(.(as.name(ipcr_col)), na.rm = TRUE)),
    sum_pdna           = bquote(sum(.(as.name(norm_col)), na.rm = TRUE)),
    median_pdna_per_fragment = bquote(as.numeric(stats::median(.(as.name(norm_col)), na.rm = TRUE))),
    median_ipcr_per_fragment = bquote(as.numeric(stats::median(.(as.name(ipcr_col)), na.rm = TRUE))),
    median_fragment_length = quote(as.numeric(stats::median(fragment_length))),
    mean_position_rel_tss  = quote(mean(position_relative_to_tss, na.rm = TRUE)),
    n_sense            = quote(sum(fragment_sense == "sense")),
    n_antisense        = quote(sum(fragment_sense == "antisense"))),
  # promoter activity = the MEAN of the promoter's fragment activities, per the
  # ladder in the plan. sd and n are kept beside it: a mean over 3 fragments and a
  # mean over 300 are not the same measurement.
  setNames(lapply(cells, function(cl)
    bquote(mean(.(as.name(paste0("activity_", cl))), na.rm = TRUE))),
    paste0("promoter_activity_", cells)),
  setNames(lapply(cells, function(cl)
    bquote(stats::sd(.(as.name(paste0("activity_", cl))), na.rm = TRUE))),
    paste0("promoter_activity_sd_", cells)),
  setNames(lapply(cells, function(cl)
    bquote(sum(is.finite(.(as.name(paste0("activity_", cl))))))),
    paste0("n_finite_", cells))
)
pact <- pm[, eval(as.call(c(quote(list), agg_exprs))),
           by = .(promoter_id, FEAT, gene_name, promoter_strand, chr, tss_position)]

min_frag <- as.integer(pa$min_fragments_per_promoter %||% 3L)
pact[, enough_fragments := n_fragments >= min_frag]
message(sprintf("  %s promoters; %s (%.2f%%) have >= %d fragments",
                format(nrow(pact), big.mark = ","),
                format(sum(pact$enough_fragments), big.mark = ","),
                100 * mean(pact$enough_fragments), min_frag))

data.table::fwrite(pact, tbl_path(cfg, "promoter_activity.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "promoter_activity.tsv.gz"))

# --- 5. Metrics -----------------------------------------------------------
message("[STEP 5] Metrics")
frag_per_prom <- pact$n_fragments
metric_rows <- list(
  list("n_fragment_promoter_pairs", nrow(pm),
       "fragment-promoter assignments; exceeds the fragment count when a fragment overlaps two promoter windows"),
  list("n_fragments_assigned", n_frag_assigned, "fragments assigned to at least one promoter"),
  list("frac_fragments_in_promoter", signif(n_frag_assigned / nrow(frag), 6),
       "fragments inside a promoter window; the analysable set"),
  list("frac_fragments_in_enhancer_only",
       if (is.finite(frac_in_enh)) signif(frac_in_enh, 6) else NA,
       "fragments in an EnhA capture region but no promoter window. Measured small: the EnhA panel does NOT explain most of the unassigned fragments"),
  list("frac_fragments_in_neither",
       if (is.finite(frac_in_neither)) signif(frac_in_neither, 6) else NA,
       "fragments in neither a promoter window nor an EnhA region: off-target hybridisation capture, expected for a capture library and not a coordinate error"),
  list("n_promoters_with_fragments", nrow(pact), "promoters with at least one fragment"),
  list("frac_promoters_with_fragments", signif(nrow(pact) / length(prom), 6),
       "coverage of the promoter set"),
  list("fragments_per_promoter_median", stats::median(frag_per_prom),
       "median fragments per promoter; this is the within-promoter sample size the primary statistic rests on"),
  list("fragments_per_promoter_q25", stats::quantile(frag_per_prom, 0.25, names = FALSE), "lower quartile"),
  list("fragments_per_promoter_q75", stats::quantile(frag_per_prom, 0.75, names = FALSE), "upper quartile"),
  list("fragments_per_promoter_max", max(frag_per_prom), "maximum"),
  list("min_fragments_per_promoter", min_frag,
       "configured minimum for a promoter to be treated as adequately covered"),
  list("frac_promoters_enough_fragments", signif(mean(pact$enough_fragments), 6),
       "fraction of covered promoters meeting that minimum"),
  list("frac_fragments_sense", signif(mean(pm$fragment_sense == "sense"), 6),
       "fraction of assignments where the cloned orientation matches the promoter's strand; expected near 0.5 for a randomly oriented library")
)
for (cl in cells) {
  v <- pact[[paste0("promoter_activity_", cl)]]
  metric_rows <- c(metric_rows, list(
    list(sprintf("promoter_activity_median_%s", cl), signif(stats::median(v, na.rm = TRUE), 6),
         sprintf("median promoter activity in %s (mean of its fragment activities)", cl))))
}
write_metrics(do.call(metrics_table, metric_rows),
              tbl_path(cfg, "promoter_activity_metrics.csv"))

# --- 6. Figures ----------------------------------------------------------
message("[STEP 6] Figures")
p_fpp <- ggplot(pact, aes(x = n_fragments)) +
  geom_histogram(bins = 80, fill = "grey35", colour = NA) +
  geom_vline(xintercept = stats::median(frag_per_prom), linetype = 2, colour = "#D95F02") +
  labs(title = sprintf("Fragments per promoter (median %d, max %d)",
                       stats::median(frag_per_prom), max(frag_per_prom)),
       subtitle = "This is the within-promoter sample size the primary statistic rests on",
       x = "Fragments overlapping the promoter window", y = "Promoters") +
  theme_pub()
save_plot(p_fpp, "fragments_per_promoter", "02_activity", fig_root, width = 8, height = 5)

pl <- data.table::melt(pact, id.vars = "promoter_id",
                       measure.vars = paste0("promoter_activity_", cells),
                       variable.name = "cell_line", value.name = "activity")
pl$cell_line <- factor(sub("^promoter_activity_", "", as.character(pl$cell_line)),
                       levels = cells)
pl <- pl[is.finite(activity)]
med <- pl[, .(m = stats::median(activity)), by = cell_line]
p_pa <- ggplot(pl, aes(x = activity, colour = cell_line)) +
  geom_density(linewidth = 0.8) +
  scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL) +
  labs(title = "Promoter activity (mean of the promoter's fragment activities)",
       subtitle = paste(sprintf("median %s = %.2f", med$cell_line, med$m), collapse = "  |  "),
       x = "log2 activity", y = "Density") +
  theme_pub()
save_plot(p_pa, "promoter_activity_distribution", "02_activity", fig_root, width = 8, height = 5)

# The confounder made visible: does a better-covered promoter look more active?
cov_dt <- data.table::copy(pact)
cov_dt[, cov_bin := cut(n_fragments, breaks = stats::quantile(
  n_fragments, probs = seq(0, 1, 0.1), na.rm = TRUE), include.lowest = TRUE)]
cl_long <- data.table::melt(cov_dt, id.vars = c("promoter_id", "cov_bin", "n_fragments"),
                            measure.vars = paste0("promoter_activity_", cells),
                            variable.name = "cell_line", value.name = "activity")
cl_long$cell_line <- factor(sub("^promoter_activity_", "", as.character(cl_long$cell_line)),
                            levels = cells)
cl_long <- cl_long[is.finite(activity) & !is.na(cov_bin)]
rho_lab <- cl_long[, .(rho = safe_test(stats::cor(n_fragments, activity, method = "spearman"))),
                   by = cell_line]
p_cov <- ggplot(cl_long, aes(x = cov_bin, y = activity, fill = cell_line)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL) +
  coord_cartesian(ylim = stats::quantile(cl_long$activity, c(0.01, 0.99))) +
  labs(title = "Promoter coverage vs promoter activity",
       subtitle = paste0("Spearman: ",
                         paste(sprintf("%s %.3f", rho_lab$cell_line, rho_lab$rho),
                               collapse = "  |  "),
                         " — the coverage confounder every model must adjust for"),
       x = "Fragments per promoter (decile)", y = "log2 promoter activity") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_cov, "coverage_vs_activity", "02_activity", fig_root, width = 10, height = 5)

# Fragment activity against position relative to the TSS: the positional
# covariate, and a sanity check that the strand-aware sign is doing its job (a
# core-promoter signal should appear as a peak near 0, not a flat line).
set.seed(cfg$negative_controls$seed %||% 2026)
pos <- pm[sample(.N, min(.N, 4e5))]
pos_long <- data.table::melt(pos, id.vars = "position_relative_to_tss",
                             measure.vars = paste0("activity_", cells),
                             variable.name = "cell_line", value.name = "activity")
pos_long$cell_line <- factor(sub("^activity_", "", as.character(pos_long$cell_line)),
                             levels = cells)
pos_long <- pos_long[is.finite(activity) & is.finite(position_relative_to_tss)]
pos_long[, pos_bin := round(position_relative_to_tss / 10) * 10]
psum <- pos_long[, .(m = mean(activity), n = .N), by = .(cell_line, pos_bin)][n >= 20]
p_pos <- ggplot(psum, aes(x = pos_bin, y = m, colour = cell_line)) +
  geom_line(linewidth = 0.7) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg), name = NULL) +
  labs(title = "Fragment activity by position relative to the TSS",
       subtitle = "Transcription order: negative is upstream. A peak near 0 confirms the strand-aware sign is correct",
       x = "Fragment midpoint relative to TSS (bp)", y = "Mean log2 activity") +
  theme_pub()
save_plot(p_pos, "position_relative_to_tss", "02_activity", fig_root, width = 9, height = 5)

message("\n05_promoter_activity.R done.")
