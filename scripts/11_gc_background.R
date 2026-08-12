#!/usr/bin/env Rscript
# ============================================================================
# 11_gc_background.R   (system R)   --- Stage B ---
#
# Build the random-genomic background that Stage D's discrimination checks are
# measured against, in TWO arms.
#
# WHY TWO ARMS, AND WHY THIS IS NOT A DETAIL. G4-forming sequence is extremely
# GC-rich, and GC content independently predicts promoter activity. So:
#   * against an UNMATCHED background, any G4 predictor looks excellent — it is
#     partly just detecting GC, and the AUROC is inflated by a confound;
#   * against a GC-MATCHED background, a predictor that is genuinely nothing but
#     a GC detector scores ~0.5 — but so does a good predictor if the matching is
#     aggressive enough to remove the very signal being tested.
# Neither number alone is interpretable. The PAIR is: a large drop from unmatched
# to matched says "mostly GC"; a small drop says "GC-independent structure". A
# sibling pipeline reported a weak matched AUROC (0.591) with no unmatched arm
# beside it, and could not distinguish those two readings at all.
#
# Windows are 201 bp — DeepG4's training width — because rule 15 is the main
# consumer and a fixed-width comparison is the only fair one for a CNN.
#
# The foreground is 201 bp windows CENTRED ON EACH PQS, not whole fragments:
# fragments are 89-1000 bp and their GC is dominated by flanking sequence, so
# matching on fragment GC would match on the wrong quantity.
#
# Inputs:   results/tables/pqs_catalog.tsv.gz    (rule 13)
#           cache/scan_regions.rds               (rule 10, as the exclusion set)
# Outputs:  cache/background_matched_n<N>_w<W>.rds
#           cache/background_unmatched_n<N>_w<W>.rds
#           results/tables/gc_background_metrics.csv
#           results/figures/04_folding/gc_background_match.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges); library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/04_folding")
fig_root <- cfg$paths$figures %||% "results/figures"

pqs_file <- tbl_path(cfg, "pqs_catalog.tsv.gz")
if (!file.exists(pqs_file))
  stop("rule-13 output missing — run `collapse_pqs` first: ", pqs_file)

gb      <- cfg$gc_background
width   <- as.integer(cfg$sequences$deepg4_width %||% 201L)
n_bg    <- as.integer(gb$n %||% 50000L)
seed    <- as.integer(gb$seed %||% 2026L)
gc_bins <- as.integer(gb$gc_bins %||% 20L)
pool_f  <- as.integer(gb$pool_factor %||% 6L)
do_unm  <- isTRUE(gb$build_unmatched_arm %||% TRUE)

genome <- get_bsgenome(cfg, cfg$genome)
sizes  <- genome_chrom_sizes(cfg, cfg$genome)

# --- 1. Foreground: 201 bp windows centred on each PQS ---------------------
message("[STEP 1] Foreground windows")
pqs <- data.table::fread(pqs_file, showProgress = FALSE)
message("  ", format(nrow(pqs), big.mark = ","), " PQS")

mid <- as.integer((pqs$motif_start_genomic + pqs$motif_end_genomic) %/% 2L)
fg <- GenomicRanges::GRanges(
  pqs$chr,
  IRanges::IRanges(start = mid - width %/% 2L, width = width),
  strand = "*")
S4Vectors::mcols(fg)$pqs_id <- pqs$pqs_id
S4Vectors::mcols(fg)$motif_strand <- pqs$motif_strand
S4Vectors::mcols(fg)$motif_score <- pqs$motif_score
names(fg) <- pqs$pqs_id

# Windows running off a chromosome end cannot be scored at full width, and a
# short window silently changes what the CNN sees. Drop them and say how many.
n_before <- length(fg)
fg <- drop_out_of_bounds(fg, sizes)
fg_seqs <- get_sequences(fg, genome)
n_free <- as.numeric(Biostrings::letterFrequency(fg_seqs, "N")) == 0
message(sprintf("  %s foreground windows of %d bp (%s dropped at a chromosome edge, %s containing N)",
                format(sum(n_free), big.mark = ","), width,
                format(n_before - length(fg), big.mark = ","),
                format(sum(!n_free), big.mark = ",")))
fg <- fg[n_free]; fg_seqs <- fg_seqs[n_free]
if (!length(fg)) stop("No usable foreground windows; nothing to match a background to.")
fg_gc <- gc_fraction(fg_seqs)

# The exclusion set: the regions the library actually covers. A background window
# drawn from inside a scanned region would not be a background at all.
excl <- if (file.exists(cache_path(cfg, "scan_regions.rds")))
  readRDS(cache_path(cfg, "scan_regions.rds")) else NULL

# --- 2. The two background arms -------------------------------------------
message("[STEP 2] GC-matched arm")
m_file <- cache_path(cfg, sprintf("background_matched_n%d_w%d.rds", n_bg, width))
matched <- cache_or_build(m_file, {
  build_gc_matched_background(fg_seqs, genome, sizes, width = width, n = n_bg,
                              gc_bins = gc_bins, seed = seed, exclude = excl,
                              pool_factor = pool_f)
})
m_gc <- gc_fraction(matched$seqs)
message(sprintf("  %s windows; median GC %.4f vs foreground %.4f",
                format(length(matched$seqs), big.mark = ","),
                stats::median(m_gc), stats::median(fg_gc)))

unmatched <- NULL; u_gc <- numeric(0)
if (do_unm) {
  message("[STEP 3] Unmatched arm")
  u_file <- cache_path(cfg, sprintf("background_unmatched_n%d_w%d.rds", n_bg, width))
  unmatched <- cache_or_build(u_file, {
    build_unmatched_background(genome, sizes, width = width, n = n_bg,
                               seed = seed + 1L, exclude = excl)
  })
  u_gc <- gc_fraction(unmatched$seqs)
  message(sprintf("  %s windows; median GC %.4f",
                  format(length(unmatched$seqs), big.mark = ","), stats::median(u_gc)))
}

# --- 3. Did the matching actually work? -----------------------------------
# A GC-matched arm that is not in fact matched would quietly turn every Stage D
# comparison back into the unmatched one while still being labelled "matched".
message("[STEP 4] Checking the match")
gc_gap_matched <- abs(stats::median(m_gc) - stats::median(fg_gc))
ks_m <- safe_test(stats::ks.test(m_gc, fg_gc)$statistic, NA_real_)
message(sprintf("  matched   |median GC difference| = %.4f, KS D = %.4f",
                gc_gap_matched, ks_m))
if (do_unm) {
  gc_gap_unmatched <- abs(stats::median(u_gc) - stats::median(fg_gc))
  message(sprintf("  unmatched |median GC difference| = %.4f", gc_gap_unmatched))
} else gc_gap_unmatched <- NA_real_

if (is.finite(gc_gap_matched) && gc_gap_matched > 0.02)
  warning(sprintf(paste0(
    "The GC-matched background's median GC differs from the foreground's by %.4f ",
    "(> 0.02). The matching has not converged — most likely the sampling pool is ",
    "too small to fill the highest GC bins, which is exactly where G4s live. ",
    "Raise gc_background.pool_factor and re-run rule 11. Until then, treat every ",
    "'matched' AUROC in rule 17 as partly unmatched."), gc_gap_matched), call. = FALSE)

# --- 4. Figure -------------------------------------------------------------
message("[STEP 5] Figure")
arms <- list(data.frame(arm = "Foreground (PQS-centred)", gc = fg_gc),
             data.frame(arm = "Background, GC-matched", gc = m_gc))
if (do_unm) arms[[3]] <- data.frame(arm = "Background, unmatched", gc = u_gc)
gcd <- dplyr::bind_rows(arms)
gcd$arm <- factor(gcd$arm, levels = unique(gcd$arm))

p_gc <- ggplot(gcd, aes(x = gc, colour = arm)) +
  geom_density(linewidth = 0.8) +
  scale_colour_manual(values = c("#D95F02", "#1B9E77", "grey55"), name = NULL) +
  labs(title = sprintf("GC content of the %d bp windows entering Stage D", width),
       subtitle = sprintf(paste0(
         "median GC: foreground %.3f, matched %.3f%s. The matched and unmatched ",
         "AUROCs in rule 17 must be read together — neither alone separates ",
         "'detects G4s' from 'detects GC'"),
         stats::median(fg_gc), stats::median(m_gc),
         if (do_unm) sprintf(", unmatched %.3f", stats::median(u_gc)) else ""),
       x = "GC fraction", y = "Density") +
  theme_pub()
save_plot(p_gc, "gc_background_match", "04_folding", fig_root, width = 9, height = 5)

# --- 5. Metrics ------------------------------------------------------------
mt <- metrics_table(
  list("window_width_bp", width,
       "DeepG4's training width; a CNN comparison at any other width is not like-for-like"),
  list("n_foreground_windows", length(fg),
       "201 bp windows centred on a PQS, N-free and fully inside a chromosome"),
  list("n_background_matched", length(matched$seqs), "GC-matched background windows drawn"),
  list("n_background_unmatched", if (do_unm) length(unmatched$seqs) else 0L,
       "unmatched arm; 0 means gc_background.build_unmatched_arm is false and the matched AUROC has no comparator"),
  list("median_gc_foreground", sprintf("%.4f", stats::median(fg_gc)), "GC fraction"),
  list("median_gc_matched", sprintf("%.4f", stats::median(m_gc)), "GC fraction"),
  list("median_gc_unmatched", if (do_unm) sprintf("%.4f", stats::median(u_gc)) else NA_character_,
       "GC fraction; the gap to the foreground is the size of the confound the matched arm removes"),
  list("gc_gap_matched", sprintf("%.4f", gc_gap_matched),
       "|median GC difference| foreground vs matched; > 0.02 triggers a warning"),
  list("gc_gap_unmatched", sprintf("%.4f", gc_gap_unmatched),
       "|median GC difference| foreground vs unmatched"),
  list("ks_statistic_matched", sprintf("%.4f", ks_m),
       "Kolmogorov-Smirnov D between foreground and matched GC; smaller is a better match"),
  list("exclusion_set_used", !is.null(excl),
       "background windows overlapping the library's scanned regions were rejected"),
  list("seed", seed, "gc_background.seed; both arms are reproducible from it")
)
write_metrics(mt, tbl_path(cfg, "gc_background_metrics.csv"))

message("\n11_gc_background.R done.")
