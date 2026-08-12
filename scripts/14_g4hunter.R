#!/usr/bin/env Rscript
# ============================================================================
# 14_g4hunter.R   (system R)   --- Stage C ---
#
# Signed G4Hunter score per fragment, and the threshold calibration that makes it
# interpretable.
#
# THE STATISTIC. G4Hunter is a per-base score (+min(run,4) for G-runs,
# -min(run,4) for C-runs) and the published 1.2/1.5 cutoffs are defined against
# its SLIDING-WINDOW MAXIMUM over ~25 nt, not against a mean over a whole region.
# A mean dilutes a 25 nt motif across a 275 bp fragment to nothing: in a sibling
# pipeline the window mean correlated with pqsfinder score at Spearman 0.0004
# while the sliding max reached 0.635. The mean is computed here too, but only as
# an explicitly labelled dilution control.
#
# THE SIGN IS THE STRAND. Reverse-complementing a sequence maps every G-run of
# length L to a C-run of length L at a mirrored position, so the per-base values
# flip sign and the window extreme flips with them:
#     g4_hunter_max(revcomp(s)) == -g4_hunter_max(s)   EXACTLY.
# There is therefore no reverse pass anywhere in this workflow -- a positive score
# means the plus strand is G-rich, a negative score means the minus strand is. The
# negative tail is also the C-rich / i-motif arm used as a directional control in
# rule 28.
#
# THE THRESHOLD IS CALIBRATED, NOT QUOTED. The sliding maximum is an extreme-value
# statistic over many overlapping windows, so its null distribution depends on the
# length scanned. Literature cutoffs (1.2/1.5) and a sibling pipeline's mm10
# calibration (2.28/2.60 at 501/1001 bp) are both wrong here. The threshold is set
# to a stated false-positive rate against random length-matched hg19 windows.
#
# EFFICIENCY. Per-base values are computed once per scan region (32 Mbp) and the
# per-fragment maxima are read off with a cumulative-sum rolling mean. Extracting
# and scoring 4.6 million fragment sequences separately would be ~1.5 Gbp of
# redundant work.
#
# Inputs:   cache/scan_regions.rds, cache/scan_seqs.rds        (rule 10)
#           cache/fragment_promoter_map.rds                    (rule 05)
# Outputs:  results/tables/fragment_g4hunter.tsv.gz
#           results/tables/g4hunter_threshold_calibration.tsv
#           results/tables/g4hunter_metrics.csv
#           cache/fragment_g4hunter_n<frag>_w<win>.rds
#           results/figures/03_g4_calls/{g4hunter_distribution,
#             g4hunter_calibration,g4hunter_vs_pqs}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges); library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/03_g4_calls")
fig_root <- cfg$paths$figures %||% "results/figures"

reg_file <- cache_path(cfg, "scan_regions.rds")
seq_file <- cache_path(cfg, "scan_seqs.rds")
map_file <- cache_path(cfg, "fragment_promoter_map.rds")
for (f in c(reg_file, seq_file, map_file))
  if (!file.exists(f)) stop("Upstream output missing — run rules 05 and 10 first: ", f)

gh  <- cfg$g4hunter
win <- as.integer(gh$window %||% 25L)

scan_gr   <- readRDS(reg_file)
scan_seqs <- readRDS(seq_file)
pmap      <- readRDS(map_file)

# One row per distinct fragment: a fragment assigned to two promoters has the same
# sequence and therefore the same score, so scoring the pairs would duplicate work.
frags <- unique(pmap[, .(fragment_id, chr, start, end, fragment_length)])
message("[STEP 1] ", format(nrow(frags), big.mark = ","), " distinct fragments, window ",
        win, " nt")

cache_file <- cache_path(cfg, sprintf("fragment_g4hunter_n%d_w%d.rds", nrow(frags), win))

# --- 1. Per-fragment scores -------------------------------------------------
# Rolling mean of the per-base values via cumulative sum: O(n) per region. For a
# fragment occupying region-relative bases [a, b], the windows that lie entirely
# inside it are roll[a .. b - win + 1], and the signed extreme of that slice is
# the fragment's score. Fragments shorter than the window fall back to their mean,
# matching g4_hunter_max()'s own behaviour.
g4h <- cache_or_build(cache_file, {
  fk <- data.table::copy(frags)
  fk[, `:=`(g4h_max = NA_real_, g4h_mean = NA_real_)]
  data.table::setkey(fk, chr)

  reg_dt <- data.table::data.table(
    idx = seq_along(scan_gr),
    chr = as.character(GenomicRanges::seqnames(scan_gr)),
    start = GenomicRanges::start(scan_gr),
    end = GenomicRanges::end(scan_gr))
  # Assign each fragment to the scan region containing it. reduce() in rule 10
  # guarantees exactly one such region, and rule 10 asserts full coverage.
  frag_gr <- GenomicRanges::GRanges(frags$chr,
    IRanges::IRanges(frags$start + 1L, frags$end), strand = "*")
  hit <- GenomicRanges::findOverlaps(frag_gr, scan_gr, type = "within",
                                     select = "first", ignore.strand = TRUE)
  if (any(is.na(hit)))
    stop(sprintf(paste0(
      "%d fragment(s) are not contained in any scan region, so their G4Hunter ",
      "score cannot be computed from the cached region sequences. Re-run rule 10."),
      sum(is.na(hit))))

  ord <- order(hit)
  hit_s <- hit[ord]
  fstart <- frags$start[ord] + 1L    # 1-based genomic
  fend   <- frags$end[ord]
  out_max <- numeric(length(ord)); out_mean <- numeric(length(ord))

  n_reg <- length(scan_seqs)
  report_every <- max(1L, n_reg %/% 20L)
  t0 <- Sys.time()
  # Fragments are sorted by region, so walk both in step.
  rle_reg <- rle(hit_s)
  pos <- 1L
  for (ri in seq_along(rle_reg$values)) {
    reg_i <- rle_reg$values[ri]
    n_in  <- rle_reg$lengths[ri]
    sl <- pos:(pos + n_in - 1L)
    pos <- pos + n_in

    s <- g4_hunter_bases(as.character(scan_seqs[[reg_i]]))
    if (is.null(s)) { out_max[sl] <- NA_real_; out_mean[sl] <- NA_real_; next }
    rs <- GenomicRanges::start(scan_gr)[reg_i]
    a <- fstart[sl] - rs + 1L          # region-relative, 1-based
    b <- fend[sl]   - rs + 1L
    cs <- c(0, cumsum(s))
    n <- length(s)
    if (n >= win) {
      roll <- (cs[(win + 1L):(n + 1L)] - cs[1L:(n - win + 1L)]) / win
      nr <- length(roll)
      for (j in seq_along(sl)) {
        lo <- a[j]; hi <- b[j] - win + 1L
        if (hi < lo) {
          # Fragment shorter than the window: fall back to its own mean.
          out_max[sl[j]] <- (cs[b[j] + 1L] - cs[a[j]]) / (b[j] - a[j] + 1L)
        } else {
          lo <- max(1L, lo); hi <- min(nr, hi)
          rr <- roll[lo:hi]
          mx <- max(rr); mn <- min(rr)
          out_max[sl[j]] <- if (abs(mx) >= abs(mn)) mx else mn
        }
        out_mean[sl[j]] <- (cs[b[j] + 1L] - cs[a[j]]) / (b[j] - a[j] + 1L)
      }
    } else {
      for (j in seq_along(sl)) {
        m <- (cs[b[j] + 1L] - cs[a[j]]) / (b[j] - a[j] + 1L)
        out_max[sl[j]] <- m; out_mean[sl[j]] <- m
      }
    }
    if (ri %% report_every == 0)
      message(sprintf("    region %s / %s (%.0f s)", format(ri, big.mark = ","),
                      format(length(rle_reg$values), big.mark = ","),
                      as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  res <- frags[ord]
  res[, g4h_max := out_max]
  res[, g4h_mean := out_mean]
  res
})

message(sprintf("  scored %s fragments; signed max median %.4f, range [%.4f, %.4f]",
                format(nrow(g4h), big.mark = ","),
                stats::median(g4h$g4h_max, na.rm = TRUE),
                min(g4h$g4h_max, na.rm = TRUE), max(g4h$g4h_max, na.rm = TRUE)))

# --- 2. Threshold calibration ---------------------------------------------
# Random genomic windows length-matched to the fragments, scored the same way.
# The threshold is the quantile of |score| that leaves the configured
# false-positive rate. Reported per length stratum because the statistic is an
# extreme value and its null therefore depends on length.
message("[STEP 2] Calibrating the threshold against random length-matched windows")
genome <- get_bsgenome(cfg, cfg$genome)
chrom_sizes <- genome_chrom_sizes(cfg, cfg$genome)
calib_n <- as.integer(gh$calib_n %||% 5000L)
fpr     <- as.numeric(gh$threshold_fpr %||% 0.05)
set.seed(as.integer(gh$calib_seed %||% 2026L))

len_breaks <- unique(stats::quantile(g4h$fragment_length, probs = seq(0, 1, 0.25),
                                     na.rm = TRUE))
g4h[, length_bin := cut(fragment_length, breaks = len_breaks, include.lowest = TRUE)]

calib_rows <- list()
for (lb in levels(g4h$length_bin)) {
  wlen <- as.integer(round(stats::median(
    g4h$fragment_length[g4h$length_bin == lb], na.rm = TRUE)))
  chr_pick <- sample(names(chrom_sizes), calib_n, replace = TRUE,
                     prob = as.numeric(chrom_sizes) / sum(as.numeric(chrom_sizes)))
  st <- floor(runif(calib_n) * (as.numeric(chrom_sizes[chr_pick]) - wlen - 1)) + 1
  rg <- GenomicRanges::GRanges(chr_pick,
                               IRanges::IRanges(as.integer(st), width = wlen), strand = "*")
  sq <- BSgenome::getSeq(genome, rg)
  ok <- as.numeric(Biostrings::letterFrequency(sq, "N")) == 0
  sq <- sq[ok]
  null_scores <- vapply(as.character(sq), g4_hunter_max, numeric(1), win = win,
                        USE.NAMES = FALSE)
  thr <- as.numeric(stats::quantile(abs(null_scores), 1 - fpr, na.rm = TRUE))
  obs <- abs(g4h$g4h_max[g4h$length_bin == lb])
  calib_rows[[length(calib_rows) + 1L]] <- data.frame(
    length_bin = lb, window_length_bp = wlen, n_null = length(null_scores),
    target_fpr = fpr, threshold = thr,
    null_median_abs = stats::median(abs(null_scores), na.rm = TRUE),
    obs_median_abs = stats::median(obs, na.rm = TRUE),
    frac_obs_above = mean(obs >= thr, na.rm = TRUE),
    fpr_at_1.2 = mean(abs(null_scores) >= 1.2, na.rm = TRUE),
    fpr_at_1.5 = mean(abs(null_scores) >= 1.5, na.rm = TRUE),
    stringsAsFactors = FALSE)
  message(sprintf("  %-18s w=%4d bp  threshold %.3f  (%.1f%% of fragments above;  FPR at the literature 1.2 = %.3f)",
                  lb, wlen, thr, 100 * mean(obs >= thr, na.rm = TRUE),
                  mean(abs(null_scores) >= 1.2, na.rm = TRUE)))
}
calib <- dplyr::bind_rows(calib_rows)
readr::write_tsv(calib, tbl_path(cfg, "g4hunter_threshold_calibration.tsv"))

# A configured threshold overrides the calibration, but the calibration is still
# reported so the override is visible rather than silent.
threshold <- gh$threshold
if (is.null(threshold) || is.na(threshold)) {
  threshold <- stats::median(calib$threshold)
  message(sprintf("  g4hunter.threshold is null -> using the calibrated median: %.3f",
                  threshold))
} else {
  threshold <- as.numeric(threshold)
  message(sprintf("  g4hunter.threshold is set to %.3f (calibrated median would be %.3f)",
                  threshold, stats::median(calib$threshold)))
}
if (any(calib$fpr_at_1.2 > 3 * fpr))
  message(sprintf(paste0(
    "  NOTE: the literature cutoff 1.2 gives a false-positive rate of up to %.3f\n",
    "  here, against the %.3f target. That is why this rule calibrates rather than\n",
    "  quoting a cutoff, and why a sibling pipeline's mm10 numbers must not be reused."),
    max(calib$fpr_at_1.2), fpr))

g4h[, g4h_positive := abs(g4h_max) >= threshold]
g4h[, g4h_strand := ifelse(!g4h_positive, NA_character_,
                           ifelse(g4h_max > 0, "+", "-"))]
g4h[, length_bin := NULL]
data.table::fwrite(g4h, tbl_path(cfg, "fragment_g4hunter.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "fragment_g4hunter.tsv.gz"))

# --- 3. Agreement with pqsfinder -----------------------------------------
# The cross-tool check that justifies using the sliding max rather than the mean.
message("[STEP 3] Agreement with pqsfinder")
pqs_file <- tbl_path(cfg, "pqs_catalog.tsv.gz")
rho_max <- NA_real_; rho_mean <- NA_real_
if (file.exists(pqs_file)) {
  pqs <- data.table::fread(pqs_file, showProgress = FALSE)
  pqs_gr <- GenomicRanges::GRanges(pqs$chr,
    IRanges::IRanges(pqs$motif_start_genomic, pqs$motif_end_genomic), strand = "*")
  fg <- GenomicRanges::GRanges(g4h$chr,
    IRanges::IRanges(g4h$start + 1L, g4h$end), strand = "*")
  ov <- GenomicRanges::findOverlaps(fg, pqs_gr, ignore.strand = TRUE)
  best <- data.table::data.table(q = S4Vectors::queryHits(ov),
                                 sc = pqs$motif_score[S4Vectors::subjectHits(ov)])
  best <- best[, .(max_pqs = max(sc)), by = q]
  g4h[, max_pqs_score := NA_real_]
  g4h[best$q, max_pqs_score := best$max_pqs]
  sub <- g4h[is.finite(max_pqs_score)]
  rho_max  <- safe_test(stats::cor(abs(sub$g4h_max),  sub$max_pqs_score, method = "spearman"))
  rho_mean <- safe_test(stats::cor(abs(sub$g4h_mean), sub$max_pqs_score, method = "spearman"))
  message(sprintf("  Spearman vs pqsfinder score, over %s fragments carrying a PQS:",
                  format(nrow(sub), big.mark = ",")))
  message(sprintf("    sliding max  %.4f   <- the statistic this workflow uses", rho_max))
  message(sprintf("    window mean  %.4f   <- the dilution control", rho_mean))
  if (is.finite(rho_max) && is.finite(rho_mean) && rho_mean > rho_max)
    warning(sprintf(paste0(
      "The window MEAN correlates with pqsfinder score better than the sliding MAX ",
      "(%.4f vs %.4f), which contradicts the reason this workflow uses the max. ",
      "Check the rolling-window arithmetic in this script before relying on either."),
      rho_mean, rho_max), call. = FALSE)
} else {
  message("  pqsfinder catalogue not present yet; skipping the cross-tool check")
}

# --- 4. Metrics ----------------------------------------------------------
metric_rows <- list(
  list("window_nt", win, "sliding-window length for the G4Hunter maximum"),
  list("threshold_used", signif(threshold, 6),
       "|score| at or above which a fragment is called G4Hunter-positive"),
  list("threshold_source", if (is.null(gh$threshold) || is.na(gh$threshold))
    "calibrated" else "configured",
    "calibrated = set to the target FPR against random length-matched hg19 windows; configured = overridden in config"),
  list("target_fpr", fpr, "false-positive rate the calibration targets"),
  list("n_fragments_scored", nrow(g4h), "distinct fragments scored"),
  list("frac_g4hunter_positive", signif(mean(g4h$g4h_positive, na.rm = TRUE), 6),
       "fraction of fragments at or above the threshold in absolute value"),
  list("frac_g_rich_plus", signif(mean(g4h$g4h_max > 0, na.rm = TRUE), 6),
       "fraction with a positive signed score, i.e. the plus strand is the G-rich one"),
  list("g4h_max_median", signif(stats::median(g4h$g4h_max, na.rm = TRUE), 6),
       "median signed sliding-window maximum"),
  list("spearman_slidingmax_vs_pqs", if (is.finite(rho_max)) signif(rho_max, 6) else NA,
       "Spearman between |sliding max| and pqsfinder score; the statistic this workflow uses"),
  list("spearman_windowmean_vs_pqs_SUPPL", if (is.finite(rho_mean)) signif(rho_mean, 6) else NA,
       "the same for the window mean, kept as a labelled dilution control; expected far lower"),
  list("fpr_at_literature_1.2_SUPPL", signif(max(calib$fpr_at_1.2), 6),
       "worst-case false-positive rate of the literature 1.2 cutoff on these fragment lengths; the reason the threshold is calibrated instead")
)
write_metrics(do.call(metrics_table, metric_rows), tbl_path(cfg, "g4hunter_metrics.csv"))

# --- 5. Figures ---------------------------------------------------------
message("[STEP 5] Figures")
set.seed(2026)
sm <- g4h[sample(.N, min(.N, 3e5))]
p_d <- ggplot(sm, aes(x = g4h_max)) +
  geom_histogram(bins = 100, fill = "grey35", colour = NA) +
  geom_vline(xintercept = c(-threshold, threshold), linetype = 2, colour = "#D95F02") +
  labs(title = sprintf("Signed G4Hunter sliding maximum (window %d nt)", win),
       subtitle = sprintf("Dashed: the calibrated threshold +/-%.3f at a %.0f%% FPR. Positive = plus strand G-rich; the negative tail is the C-rich arm used as a directional control",
                          threshold, 100 * fpr),
       x = "Signed G4Hunter score", y = "Fragments") +
  theme_pub()
save_plot(p_d, "g4hunter_distribution", "03_g4_calls", fig_root, width = 9, height = 5)

cl <- data.table::melt(data.table::as.data.table(calib),
                       id.vars = c("length_bin", "window_length_bp"),
                       measure.vars = c("threshold", "fpr_at_1.2", "fpr_at_1.5"),
                       variable.name = "quantity", value.name = "value")
p_cal <- ggplot(cl, aes(x = factor(window_length_bp), y = value, fill = quantity)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = fpr, linetype = 2, colour = "grey40") +
  scale_fill_manual(values = c(threshold = "#1B9E77", fpr_at_1.2 = "#D95F02",
                               fpr_at_1.5 = "#7570B3"),
                    labels = c("calibrated threshold", "FPR at 1.2", "FPR at 1.5"),
                    name = NULL) +
  labs(title = "G4Hunter threshold calibration by fragment length",
       subtitle = sprintf("Dashed line = the %.0f%% target FPR. The literature cutoffs miss it because the sliding maximum is an extreme-value statistic",
                          100 * fpr),
       x = "Window length (bp)", y = NULL) +
  theme_pub()
save_plot(p_cal, "g4hunter_calibration", "03_g4_calls", fig_root, width = 9, height = 5)

if (is.finite(rho_max)) {
  sub <- g4h[is.finite(max_pqs_score)]
  sub <- sub[sample(.N, min(.N, 2e5))]
  p_vs <- ggplot(sub, aes(x = max_pqs_score, y = abs(g4h_max))) +
    geom_hex(bins = 60) +
    scale_fill_viridis_c(trans = "log10", name = "fragments") +
    geom_hline(yintercept = threshold, linetype = 2, colour = "#D95F02") +
    labs(title = "G4Hunter sliding maximum vs pqsfinder score",
         subtitle = sprintf("Spearman %.3f for the sliding max against %.3f for the window mean — the reason the max is the statistic used",
                            rho_max, rho_mean),
         x = "Highest pqsfinder score in the fragment", y = "|G4Hunter sliding max|") +
    theme_pub()
  save_plot(p_vs, "g4hunter_vs_pqs", "03_g4_calls", fig_root, width = 8, height = 5)
}

message("\n14_g4hunter.R done.")
