#!/usr/bin/env Rscript
# ============================================================================
# 10_extract_sequences.R   (system R)   --- Stage B ---
#
# Extract the sequence the G4 callers will scan.
#
# WHAT GETS SCANNED, AND WHY. The obvious choice -- the 401 bp promoter windows --
# is wrong for a fragment-level analysis: library fragments are 89-1000 bp and
# only have to OVERLAP a window, so a fragment routinely extends past the window
# edge. Scanning windows only would leave part of many fragments un-scanned and
# would systematically under-call G4s in exactly the fragments that reach
# furthest from the TSS. Scanning each fragment separately is the other extreme:
# 4.6 million overlapping fragments would rescan the same bases hundreds of times.
#
# So the scan target is `reduce()` of the genomic extents of the assigned
# fragments: every base that belongs to any analysed fragment is covered exactly
# once, and nothing else is scanned. Promoter windows are extracted too, for the
# promoter-level work and for the metaprofiles.
#
# SEQUENCE ORIENTATION. Sequence is extracted with a strand-"*" range, i.e.
# genomic-forward, ALWAYS. Strand-aware getSeq() would reverse-complement
# minus-strand regions while the coordinate arithmetic downstream assumes forward
# orientation, which mirrors every minus-strand motif position and inverts the
# template/non-template call. Strand is carried as a column, never implied by the
# sequence.
#
# Inputs:   cache/promoters.rds                      (rule 04)
#           cache/fragment_promoter_map.rds           (rule 05)
# Outputs:  cache/scan_regions.rds, cache/scan_seqs.rds
#           cache/promoter_seqs.rds
#           results/tables/scan_region_metrics.csv
#           results/figures/01_qc/scan_region_widths.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges); library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/01_qc")
fig_root <- cfg$paths$figures %||% "results/figures"

prom_file <- cache_path(cfg, "promoters.rds")
map_file  <- cache_path(cfg, "fragment_promoter_map.rds")
for (f in c(prom_file, map_file))
  if (!file.exists(f)) stop("Upstream output missing — run rules 04 and 05 first: ", f)

genome <- get_bsgenome(cfg, cfg$genome)
chrom_sizes <- genome_chrom_sizes(cfg, cfg$genome)

# --- 1. Promoter window sequences ------------------------------------------
message("[STEP 1] Promoter window sequences")
prom <- readRDS(prom_file)
# Strip strand for extraction; it stays available on `prom` itself.
prom_fwd <- prom
GenomicRanges::strand(prom_fwd) <- "*"
prom_fwd <- drop_out_of_bounds(prom_fwd, chrom_sizes)
prom_seqs <- get_sequences(prom_fwd, genome)
names(prom_seqs) <- S4Vectors::mcols(prom_fwd)$promoter_id
saveRDS(prom_seqs, cache_path(cfg, "promoter_seqs.rds"))
message(sprintf("  %s promoter windows, all %d bp",
                format(length(prom_seqs), big.mark = ","),
                unique(Biostrings::width(prom_seqs))[1]))

# --- 2. Scan regions -------------------------------------------------------
message("[STEP 2] Building scan regions from the assigned fragments")
pmap <- readRDS(map_file)
frag_gr <- GenomicRanges::GRanges(
  seqnames = pmap$chr,
  ranges   = IRanges::IRanges(start = pmap$start + 1L, end = pmap$end),
  strand   = "*")
n_frag_unique <- length(unique(pmap$fragment_id))
scan_gr <- GenomicRanges::reduce(frag_gr, ignore.strand = TRUE)
message(sprintf("  %s assigned fragments -> %s merged scan regions",
                format(n_frag_unique, big.mark = ","),
                format(length(scan_gr), big.mark = ",")))

total_frag_bp <- sum(as.numeric(GenomicRanges::width(frag_gr)))
total_scan_bp <- sum(as.numeric(GenomicRanges::width(scan_gr)))
message(sprintf("  %.1f Mbp to scan (vs %.1f Mbp if every fragment were scanned separately: %.0fx less)",
                total_scan_bp / 1e6, total_frag_bp / 1e6, total_frag_bp / total_scan_bp))

scan_gr <- drop_out_of_bounds(scan_gr, chrom_sizes)
scan_gr$scan_id <- sprintf("scan_%07d", seq_along(scan_gr))
names(scan_gr) <- scan_gr$scan_id

# Completeness assertion: every assigned fragment must lie ENTIRELY inside a scan
# region. If this fails, some fragment has un-scanned bases and its G4 status is
# not trustworthy. reduce() guarantees it, so a failure means the ranges were
# built from something other than the assigned fragments.
uncovered <- GenomicRanges::setdiff(frag_gr, scan_gr, ignore.strand = TRUE)
if (length(uncovered) > 0)
  stop(sprintf(paste0(
    "%s fragment bases in %d interval(s) lie outside every scan region, so those ",
    "fragments' G4 status would rest on partially scanned sequence. Scan regions ",
    "must be reduce() of the fragment extents; the usual cause is a region dropped ",
    "for running off a chromosome end."),
    format(sum(as.numeric(GenomicRanges::width(uncovered))), big.mark = ","),
    length(uncovered)))
message("  completeness check passed: every assigned fragment base lies inside a scan region")

# --- 3. Scan-region sequences ---------------------------------------------
message("[STEP 3] Extracting scan-region sequences (genomic-forward)")
scan_seqs <- get_sequences(scan_gr, genome)
names(scan_seqs) <- scan_gr$scan_id
n_freq <- as.numeric(Biostrings::letterFrequency(scan_seqs, "N", as.prob = TRUE))
if (any(n_freq > 0))
  message(sprintf("  %d region(s) contain N (max N fraction %.4f); pqsfinder handles these",
                  sum(n_freq > 0), max(n_freq)))
saveRDS(scan_gr, cache_path(cfg, "scan_regions.rds"))
saveRDS(scan_seqs, cache_path(cfg, "scan_seqs.rds"))
message("  cached ", cache_path(cfg, "scan_seqs.rds"))

# --- 4. Metrics ----------------------------------------------------------
w <- as.numeric(GenomicRanges::width(scan_gr))
metric_rows <- list(
  list("n_promoter_windows", length(prom_seqs), "promoter windows with extracted sequence"),
  list("n_assigned_fragments", n_frag_unique,
       "distinct fragments assigned to at least one promoter; these define the scan target"),
  list("n_scan_regions", length(scan_gr),
       "merged regions actually scanned: reduce() of the assigned fragments' extents"),
  list("scan_bp_total", format(total_scan_bp, scientific = FALSE),
       "total bases scanned"),
  list("scan_bp_if_per_fragment_SUPPL", format(total_frag_bp, scientific = FALSE),
       "bases that would be scanned if every fragment were scanned separately; the redundancy reduce() removes"),
  list("scan_region_width_median", stats::median(w), "median scan-region width (bp)"),
  list("scan_region_width_max", max(w), "widest scan region (bp)"),
  list("n_regions_with_N", sum(n_freq > 0), "scan regions containing at least one N base")
)
write_metrics(do.call(metrics_table, metric_rows), tbl_path(cfg, "scan_region_metrics.csv"))

# --- 5. Figure -----------------------------------------------------------
p_w <- ggplot(data.frame(w = w), aes(x = w)) +
  geom_histogram(bins = 80, fill = "grey35", colour = NA) +
  geom_vline(xintercept = 401, linetype = 2, colour = "#D95F02") +
  scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(title = sprintf("Scan-region widths (median %s bp, max %s bp)",
                       format(stats::median(w), big.mark = ","),
                       format(max(w), big.mark = ",")),
       subtitle = "Merged extents of the assigned fragments. Dashed line = the 401 bp promoter window, which they exceed by design",
       x = "Region width (bp)", y = "Regions") +
  theme_pub()
save_plot(p_w, "scan_region_widths", "01_qc", fig_root, width = 8, height = 5)

message("\n10_extract_sequences.R done.")
