#!/usr/bin/env Rscript
# ============================================================================
# 12_scan_pqs.R   (system R)   --- Stage C ---
#
# Call putative quadruplex sequences (PQS) with pqsfinder, ONE STRAND AT A TIME.
#
# This is the pivot of the whole workflow. pqsfinder accepts strand = "*", and
# using it would be a mistake here: "*" merges the two strands into one result
# set, and the template vs non-template distinction -- the question this project
# exists to ask -- cannot be recovered afterwards. Scanning "+" and then "-"
# separately gives every hit an unambiguous genomic strand by construction,
# because the sequence handed in is always genomic-forward (rule 10).
#
# Coordinates are converted to genomic space immediately and never left relative
# to a sequence. In a sibling pipeline, sequence was extracted strand-aware
# (so minus-strand regions were reverse-complemented) while positions were mapped
# back with `region_start + motif_start - 1`, which assumes forward orientation.
# Every minus-strand motif position was mirrored and every template/non-template
# call inverted. STEP 2 below asserts the mapping used here against the genome on
# a 2,000-hit sample, and hard-fails rather than warning.
#
# Inputs:   cache/scan_regions.rds, cache/scan_seqs.rds     (rule 10)
# Outputs:  results/tables/pqs_catalog_raw.tsv.gz
#           results/tables/pqs_scan_metrics.csv
#           cache/pqs_raw_n<regions>_ms<min_score>_v2.rds
#           results/figures/03_g4_calls/{pqs_score_distribution,
#             pqs_per_region,pqs_strand_balance}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges); library(Biostrings); library(pqsfinder)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/03_g4_calls")
fig_root <- cfg$paths$figures %||% "results/figures"

reg_file <- cache_path(cfg, "scan_regions.rds")
seq_file <- cache_path(cfg, "scan_seqs.rds")
for (f in c(reg_file, seq_file))
  if (!file.exists(f)) stop("rule-10 output missing — run `extract_sequences` first: ", f)

pq <- cfg$pqsfinder
min_score <- as.integer(pq$min_score %||% 47L)
strands   <- pq$strands %||% c("+", "-")
if ("*" %in% strands)
  stop("pqsfinder.strands contains \"*\". Scan each strand separately instead: \"*\" ",
       "merges the strands and makes the template/non-template classification, ",
       "which is the point of this workflow, unrecoverable.")

scan_gr   <- readRDS(reg_file)
scan_seqs <- readRDS(seq_file)
stopifnot(length(scan_gr) == length(scan_seqs))

# Cache key carries every parameter that determines the contents, so changing
# min_score forces a rebuild instead of silently reusing a stale catalogue. The
# trailing schema tag covers changes to the OUTPUT CONVENTION, which no parameter
# encodes: v2 is when motif_sequence became strand-oriented (G-rich on both
# strands) rather than genomic-forward. Bump it whenever scan_pqs_one's columns
# change meaning, or a cache built by the previous convention will be reused and
# the change will appear to have had no effect.
cache_file <- cache_path(cfg, sprintf("pqs_raw_n%d_ms%d_v2.rds", length(scan_gr), min_score))

# --- 1. Scan ---------------------------------------------------------------
message("[STEP 1] pqsfinder over ", format(length(scan_gr), big.mark = ","),
        " regions x ", length(strands), " strands (min_score = ", min_score, ")")
message("  ", sprintf("%.1f Mbp per strand", sum(as.numeric(width(scan_gr))) / 1e6))

# NOTE ON LOG NOISE: pqsfinder prints "Searching on sense strand... / Search
# status: finished" for every call, from C++ via Rprintf. R's sink() only
# redirects R-level connections, so it cannot suppress this, and `verbose = FALSE`
# does not either -- these two lines are unconditional. With ~54,000 calls the log
# therefore carries ~108,000 lines of scanner chatter on STDOUT. Every message
# this script emits itself -- progress, checks, gates -- goes to STDERR, so
# filtering the log with `grep -v "Search status"` leaves the real content intact.
# Do not attempt to silence it by wrapping the call in capture.output(): the
# assignment does not escape capture.output's frame, the result is silently NULL,
# and every scan returns zero hits.
pqs <- cache_or_build(cache_file, ({
  reg_start <- GenomicRanges::start(scan_gr)
  reg_chr   <- as.character(GenomicRanges::seqnames(scan_gr))
  ids       <- scan_gr$scan_id
  n <- length(scan_seqs)
  report_every <- max(1L, n %/% 40L)
  t0 <- Sys.time()
  out <- vector("list", n * length(strands))
  k <- 0L
  for (si in seq_along(strands)) {
    strand_i <- strands[si]
    message("  strand ", strand_i)
    for (i in seq_len(n)) {
      if (i %% report_every == 0) {
        el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        message(sprintf("    %s / %s  (%.0f%%, %.0f s elapsed)",
                        format(i, big.mark = ","), format(n, big.mark = ","),
                        100 * i / n, el))
      }
      df <- scan_pqs_one(
        scan_seqs[[i]], ids[i], strand_i,
        min_score = min_score, max_len = as.integer(pq$max_len %||% 50L),
        max_bulges = as.integer(pq$max_bulges %||% 3L),
        max_mismatches = as.integer(pq$max_mismatches %||% 3L),
        max_defects = as.integer(pq$max_defects %||% 3L),
        overlapping = isTRUE(pq$overlapping),
        min_seq_length = as.integer(pq$min_seq_length %||% 15L))
      if (!nrow(df)) next
      # Sequence-relative -> genomic. The sequence is genomic-forward for BOTH
      # strands (rule 10), so this single expression is correct on both and there
      # is no strand branch to get wrong.
      df$chr <- reg_chr[i]
      df$motif_start_genomic <- reg_start[i] + df$motif_start - 1L
      df$motif_end_genomic   <- reg_start[i] + df$motif_end   - 1L
      k <- k + 1L
      out[[k]] <- df
    }
  }
  res <- data.table::rbindlist(out[seq_len(k)])
  message(sprintf("  %s PQS in %.1f min", format(nrow(res), big.mark = ","),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res
}))

if (!nrow(pqs))
  stop("pqsfinder returned no hits at min_score = ", min_score,
       ". Lower pqsfinder.min_score (20 detects more imperfect G4s) or check that ",
       "cache/scan_seqs.rds contains real sequence.")

# scan_pqs_one() calls the region column seq_id: it is a generic helper and knows
# nothing about scan regions. Everything else in the pipeline calls this identifier
# scan_id -- rule 10 mints it, and the per-region metrics here and in rule 13
# aggregate by that name -- so rename once, here, rather than teaching every
# consumer both spellings. Guarded, so a cache written before this rename (the RDS
# stores whatever scan_pqs_one produced) still loads: renaming inside the helper
# instead would invalidate the key and cost another 20-minute scan for a column name.
if ("seq_id" %in% names(pqs)) data.table::setnames(pqs, "seq_id", "scan_id")

pqs[, pqs_id := sprintf("pqs_%08d", seq_len(.N))]
pqs[, motif_width := motif_end - motif_start + 1L]
data.table::setcolorder(pqs, c("pqs_id", "scan_id", "chr", "motif_start_genomic",
                               "motif_end_genomic", "motif_strand", "motif_score"))
data.table::fwrite(pqs, tbl_path(cfg, "pqs_catalog_raw.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "pqs_catalog_raw.tsv.gz"))

# --- 2. Structural checks -------------------------------------------------
message("[STEP 2] Structural checks")
# Both strands must be represented, and neither may dominate completely. A
# catalogue that is 100% one strand means the per-strand loop collapsed.
strand_tab <- table(pqs$motif_strand)
print(strand_tab)
pct_plus <- 100 * sum(pqs$motif_strand == "+") / nrow(pqs)
message(sprintf("  plus strand: %.2f%%", pct_plus))
invisible(warn_if_all_extreme(c(pct_plus), "PQS plus-strand percentage",
                    "Both strands must be scanned; check pqsfinder.strands."))
if (length(strand_tab) < 2)
  warning(sprintf(paste0(
    "The PQS catalogue contains only the '%s' strand. The template vs ",
    "non-template comparison cannot be made from this. Check pqsfinder.strands ",
    "and that the per-strand loop ran twice."), names(strand_tab)[1]), call. = FALSE)

# Every motif must lie inside the region it was called in.
pqs_gr <- GenomicRanges::GRanges(pqs$chr,
  IRanges::IRanges(pqs$motif_start_genomic, pqs$motif_end_genomic), strand = "*")
inside <- IRanges::overlapsAny(pqs_gr, scan_gr, type = "within", ignore.strand = TRUE)
if (!all(inside))
  stop(sprintf(paste0(
    "%d of %d PQS fall outside the scan regions they were called from, so the ",
    "sequence-relative to genomic coordinate mapping is wrong. Expected mapping: ",
    "motif_start_genomic = region_start + motif_start - 1."),
    sum(!inside), length(inside)))
message("  all PQS lie within their scan region")

# The reported motif sequence must match the genome at the reported coordinates
# on the reported strand. This is the direct test of the coordinate mapping, and
# it is the check that would have caught the sibling pipeline's minus-strand bug.
genome <- get_bsgenome(cfg, cfg$genome)
set.seed(42)
chk <- pqs[sample(.N, min(2000L, .N))]
chk_gr <- GenomicRanges::GRanges(chk$chr,
  IRanges::IRanges(chk$motif_start_genomic, chk$motif_end_genomic), strand = "*")
gseq <- BSgenome::getSeq(genome, chk_gr)
expect <- ifelse(chk$motif_strand == "-",
                 as.character(Biostrings::reverseComplement(
                   Biostrings::DNAStringSet(chk$motif_sequence))),
                 chk$motif_sequence)
agree <- toupper(as.character(gseq)) == toupper(expect)
message(sprintf("  motif sequence matches the genome at its coordinates in %.2f%% of %d sampled hits",
                100 * mean(agree), nrow(chk)))
if (mean(agree) < 0.99)
  stop(sprintf(paste0(
    "Only %.1f%% of sampled PQS sequences match the genome at their reported ",
    "coordinates and strand. The coordinate mapping or the strand convention is ",
    "wrong. Note pqsfinder reports the motif on the strand it was asked to scan, ",
    "so a minus-strand hit's reported sequence is the reverse complement of the ",
    "forward genomic sequence."), 100 * mean(agree)))

# motif_sequence must be G-rich ON BOTH STRANDS, because it is stored on the
# motif's own strand. This is the check the sequence-vs-genome test above cannot
# make: pqsfinder returns views on the input, so before this was fixed every
# minus-strand motif was the C-rich forward text -- coordinates perfectly correct,
# and G4ShapePredictor happily classifying topology from the complement of the
# quadruplex. G fraction is the cheapest statistic that separates the two.
g_frac <- Biostrings::letterFrequency(
  Biostrings::DNAStringSet(pqs$motif_sequence), "G", as.prob = TRUE)[, 1]
g_by_strand <- tapply(g_frac, pqs$motif_strand, median)
message("  median G fraction of motif_sequence by strand: ",
        paste(sprintf("%s = %.3f", names(g_by_strand), g_by_strand), collapse = ", "))
if (any(g_by_strand < 0.4))
  stop(sprintf(paste0(
    "motif_sequence is not G-rich on strand(s) %s (median G fraction %s). It is ",
    "stored on the motif's own strand, so both strands must be G-rich. A C-rich ",
    "minus strand means the reverse complement in scan_pqs_one() was dropped, and ",
    "rule 16 would classify topology from the complement of the quadruplex."),
    paste(names(g_by_strand)[g_by_strand < 0.4], collapse = ", "),
    paste(sprintf("%.3f", g_by_strand[g_by_strand < 0.4]), collapse = ", ")))

# --- 3. Metrics -----------------------------------------------------------
message("[STEP 3] Metrics")
per_region <- pqs[, .N, by = scan_id]
metric_rows <- list(
  list("min_score", min_score, "pqsfinder score threshold; 47 = stable G4, 20 detects more imperfect ones"),
  list("strands_scanned", paste(strands, collapse = ","),
       "each scanned separately so every hit has an unambiguous genomic strand"),
  list("n_pqs_raw", nrow(pqs), "PQS called before overlapping registers are collapsed (rule 13)"),
  list("n_pqs_plus", sum(pqs$motif_strand == "+"), "PQS on the plus strand"),
  list("n_pqs_minus", sum(pqs$motif_strand == "-"), "PQS on the minus strand"),
  list("pct_plus", signif(pct_plus, 6),
       "plus-strand percentage; near 50 for an unbiased genome-wide scan, and a value of 0 or 100 indicates the per-strand loop failed"),
  list("n_regions_with_pqs", nrow(per_region), "scan regions containing at least one PQS"),
  list("frac_regions_with_pqs", signif(nrow(per_region) / length(scan_gr), 6),
       "fraction of scan regions with at least one PQS"),
  list("pqs_score_median", stats::median(pqs$motif_score), "median PQS score"),
  list("pqs_score_max", max(pqs$motif_score), "highest PQS score"),
  list("pqs_width_median", stats::median(pqs$motif_width), "median PQS width (bp)"),
  list("motif_sequence_genome_agreement", signif(mean(agree), 6),
       "fraction of sampled PQS whose reported sequence matches the genome at its coordinates and strand; the coordinate-mapping regression test"),
  list("motif_g_fraction_plus", signif(as.numeric(g_by_strand["+"]), 6),
       "median G fraction of motif_sequence on the plus strand"),
  list("motif_g_fraction_minus", signif(as.numeric(g_by_strand["-"]), 6),
       "median G fraction of motif_sequence on the minus strand; must also be high because motif_sequence is stored on the motif's own strand, and a low value means rule 16 is classifying topology from the C-rich complement")
)
write_metrics(do.call(metrics_table, metric_rows), tbl_path(cfg, "pqs_scan_metrics.csv"))

# --- 4. Figures ----------------------------------------------------------
message("[STEP 4] Figures")
p_sc <- ggplot(pqs, aes(x = motif_score, fill = motif_strand)) +
  geom_histogram(bins = 80, position = "identity", alpha = 0.6) +
  scale_fill_manual(values = c("+" = "#1B9E77", "-" = "#D95F02"), name = "Strand") +
  labs(title = sprintf("PQS score distribution (%s hits, min_score = %d)",
                       format(nrow(pqs), big.mark = ","), min_score),
       subtitle = sprintf("median %d, max %d", stats::median(pqs$motif_score),
                          max(pqs$motif_score)),
       x = "pqsfinder score", y = "PQS") +
  theme_pub()
save_plot(p_sc, "pqs_score_distribution", "03_g4_calls", fig_root, width = 8, height = 5)

p_pr <- ggplot(per_region, aes(x = N)) +
  geom_histogram(bins = 60, fill = "grey35", colour = NA) +
  labs(title = "PQS per scan region",
       subtitle = sprintf("%.1f%% of the %s scan regions contain at least one PQS",
                          100 * nrow(per_region) / length(scan_gr),
                          format(length(scan_gr), big.mark = ",")),
       x = "PQS in region", y = "Regions") +
  theme_pub()
save_plot(p_pr, "pqs_per_region", "03_g4_calls", fig_root, width = 8, height = 5)

sb <- as.data.frame(strand_tab); names(sb) <- c("strand", "n")
p_sb <- ggplot(sb, aes(x = strand, y = n, fill = strand)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 3.4) +
  scale_fill_manual(values = c("+" = "#1B9E77", "-" = "#D95F02")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = sprintf("PQS by genomic strand (%.2f%% plus)", pct_plus),
       subtitle = "Each strand scanned separately; a value at 0% or 100% would mean the per-strand loop failed",
       x = NULL, y = "PQS") +
  theme_pub()
save_plot(p_sb, "pqs_strand_balance", "03_g4_calls", fig_root, width = 6, height = 5)

message("\n12_scan_pqs.R done.")
