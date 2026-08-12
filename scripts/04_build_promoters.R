#!/usr/bin/env Rscript
# ============================================================================
# 04_build_promoters.R   (system R)   --- Stage A ---
#
# Establish the promoter windows the MPRA was designed against. Two routes,
# selected by promoters.source:
#
#   "authors"      Use the TSS selection the study's own preprocessing pipeline
#                  ships (PARM_preprocessing_pipeline, example_data/
#                  regulatory_features/tss_selection_m300_p100/chr*.bed).
#                  Exactly 30,607 promoter windows of 401 bp, named
#                  0_<GENE>_<TRANSCRIPT>, plus 29,297 EnhA enhancer regions.
#                  This is the default and the authoritative route.
#
#   "reconstruct"  Rebuild from GENCODE + FANTOM5 as the Methods describe.
#                  Retained for transparency, not as an equivalent: it yields
#                  92,544 windows, and only 36.4% of the authors' transcript IDs
#                  exist in GENCODE v19 at all, so the study used a DIFFERENT
#                  release. The reconstruction is therefore not an independent
#                  check of their selection.
#
# The cross-check matches on transcript ID rather than position, which separates
# the two possible disagreements. Measured: 36.4% of their transcripts are in
# this release (a release mismatch, expected), but for the 11,143 shared ones our
# window geometry reproduces the GENCODE TSS in 100.00% of cases (a genuine
# regression test on the strand handling, and it passes).
#
# The enhancer rows are carried through separately, and rule 05 accounts for
# where every fragment lands. Measured: 80.1% of library fragments fall in a
# promoter window, 0.2% in an EnhA region and 19.7% in neither. The EnhA panel was
# the obvious explanation for the shortfall and it is NOT the explanation -- the
# bulk is off-target hybridisation capture, which is expected for a capture
# library and is not a coordinate error.
#
# See docs/decisions/promoter-annotation.md.
#
# Inputs:   config promoters.*
#           data/reference/tss_selection_m300_p100/chr*.bed   (source "authors")
#           data/reference/{gencode,cage}                     (reconstruction)
# Outputs:  results/tables/promoter_windows.tsv.gz
#           results/tables/enhancer_windows.tsv.gz
#           results/tables/promoter_annotation_metrics.csv
#           results/tables/promoter_filter_waterfall.csv
#           cache/promoters.rds, cache/enhancers.rds
#           results/figures/01_qc/{promoters_per_chromosome,
#             tss_filter_waterfall,promoter_source_concordance}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges); library(rtracklayer)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/01_qc")
fig_root <- cfg$paths$figures %||% "results/figures"

pr <- cfg$promoters
genome <- get_bsgenome(cfg, cfg$genome)
std_chroms <- genome_config(cfg, cfg$genome)$std_chroms
source_mode <- pr$source %||% "authors"
if (!source_mode %in% c("authors", "reconstruct"))
  stop("Unknown promoters.source: '", source_mode, "'. Use \"authors\" or \"reconstruct\".")

steps <- list()
note_step <- function(label, n, detail) {
  steps[[length(steps) + 1L]] <<- data.frame(
    step = length(steps) + 1L, label = label, n_tss = n, detail = detail,
    stringsAsFactors = FALSE)
  message(sprintf("  %-46s %s", label, format(n, big.mark = ",")))
}

# ===========================================================================
# Route 1: the authors' TSS selection
# ===========================================================================
read_authors_tss <- function() {
  dir <- pr$authors_tss_dir %||% "data/reference/tss_selection_m300_p100"
  files <- file.path(dir, sprintf("tss_selection_m300_p100_chr%s.bed",
                                  c(as.character(1:22), "X")))
  present <- file.exists(files)
  if (!any(present))
    stop("No TSS selection BEDs found in ", dir,
         "\nFetch them first: scripts/01_download_data.sh --refs")
  if (!all(present))
    warning(sprintf(paste0(
      "%d of %d TSS selection files are missing (%s). The promoter set will be ",
      "incomplete and the count will not match the published 30,607."),
      sum(!present), length(files),
      paste(basename(files[!present]), collapse = ", ")), call. = FALSE)

  bed <- data.table::rbindlist(lapply(files[present], function(f)
    data.table::fread(f, header = FALSE, showProgress = FALSE, select = 1:6,
                      col.names = c("chr", "start", "end", "name", "score", "strand"))))
  note_step("authors' TSS selection rows", nrow(bed), basename(dir))
  bed
}

parse_feat <- function(name) {
  # 0_<GENE>_<TRANSCRIPT>, e.g. 0_MTATP8P1_ENST00000467115.1. The gene symbol can
  # itself contain underscores, so split off the known first and last fields and
  # rejoin the middle rather than assuming exactly three parts.
  body <- sub("^[01]_", "", name)
  txid <- ifelse(grepl("_ENST[0-9.]+$", body), sub("^.*_(ENST[0-9.]+)$", "\\1", body),
                 NA_character_)
  gene <- ifelse(is.na(txid), body, sub("_ENST[0-9.]+$", "", body))
  list(gene_name = gene, transcript_id = txid)
}

# ===========================================================================
# Route 2: reconstruction from GENCODE + FANTOM5
# ===========================================================================
reconstruct_tss <- function(quiet = FALSE) {
  if (!file.exists(pr$gencode_local) || !file.exists(pr$fantom5_local)) {
    if (!quiet) message("  reconstruction skipped: GENCODE or FANTOM5 file missing")
    return(NULL)
  }
  gtf <- cache_or_build(cache_path(cfg, "gencode_transcripts.rds"), {
    g <- rtracklayer::import(pr$gencode_local, feature.type = "transcript")
    GenomeInfoDb::seqlevelsStyle(g) <- "UCSC"
    g
  })
  gene_types <- as.character(unlist(pr$gene_types %||% character(0)))
  if (length(gene_types)) gtf <- gtf[S4Vectors::mcols(gtf)$gene_type %in% gene_types]
  gtf <- gtf[as.character(GenomicRanges::seqnames(gtf)) %in% std_chroms]
  gtf <- GenomeInfoDb::keepSeqlevels(gtf, std_chroms, pruning.mode = "coarse")

  # TSS = the 5' end: `start` on +, `end` on -. resize(fix = "start") is
  # strand-aware and does exactly this.
  tss <- GenomicRanges::resize(gtf, width = 1L, fix = "start")
  S4Vectors::mcols(tss) <- S4Vectors::mcols(gtf)[, intersect(
    c("gene_id", "gene_name", "gene_type", "transcript_id"),
    names(S4Vectors::mcols(gtf))), drop = FALSE]
  key <- paste(GenomicRanges::seqnames(tss), GenomicRanges::start(tss),
               GenomicRanges::strand(tss), sep = ":")
  tss <- tss[!duplicated(key)]

  cage <- cache_or_build(cache_path(cfg, "fantom5_cage_peaks.rds"), {
    bed <- data.table::fread(pr$fantom5_local, header = FALSE, showProgress = FALSE,
                             select = 1:6,
                             col.names = c("chr", "start", "end", "name", "score", "strand"))
    bed_to_granges(as.data.frame(bed), genome, stranded = TRUE)
  })
  maxd <- as.numeric(pr$fantom5_max_distance %||% 500)
  same_strand <- isTRUE(pr$fantom5_require_same_strand %||% TRUE)
  tss_win <- suppressWarnings(GenomicRanges::resize(tss, width = 2 * maxd + 1L,
                                                   fix = "center"))
  hits <- GenomicRanges::findOverlaps(tss_win, cage, ignore.strand = !same_strand)
  tss <- tss[sort(unique(S4Vectors::queryHits(hits)))]
  tss
}

# ===========================================================================
# Build
# ===========================================================================
message("[STEP 1] promoters.source = ", source_mode)
enh <- NULL

if (identical(source_mode, "authors")) {
  bed <- read_authors_tss()
  ppre <- pr$promoter_prefix %||% "0_"
  epre <- pr$enhancer_prefix %||% "1_"

  pbed <- bed[startsWith(name, ppre)]
  ebed <- bed[startsWith(name, epre)]
  note_step(sprintf("promoter rows (prefix '%s')", ppre), nrow(pbed), "")
  note_step(sprintf("enhancer rows (prefix '%s')", epre), nrow(ebed), "carried separately")

  other <- nrow(bed) - nrow(pbed) - nrow(ebed)
  if (other > 0)
    warning(sprintf(paste0(
      "%d row(s) in the TSS selection match neither the promoter prefix '%s' nor ",
      "the enhancer prefix '%s'. They are dropped. Check promoters.promoter_prefix ",
      "against results/tables/promoter_filter_waterfall.csv."), other, ppre, epre),
      call. = FALSE)

  prom <- bed_to_granges(as.data.frame(pbed), genome, keep_cols = "name",
                         stranded = TRUE)
  ids <- parse_feat(S4Vectors::mcols(prom)$name)
  S4Vectors::mcols(prom)$gene_name <- ids$gene_name
  S4Vectors::mcols(prom)$transcript_id <- ids$transcript_id
  # FEAT is the study's own promoter identifier and is kept verbatim, so any
  # cross-reference to the published work is a string match rather than a guess.
  S4Vectors::mcols(prom)$FEAT <- S4Vectors::mcols(prom)$name
  S4Vectors::mcols(prom)$name <- NULL

  if (nrow(ebed)) {
    enh <- bed_to_granges(as.data.frame(ebed), genome, keep_cols = "name",
                          stranded = FALSE)
    S4Vectors::mcols(enh)$FEAT <- S4Vectors::mcols(enh)$name
    S4Vectors::mcols(enh)$name <- NULL
    enh$enhancer_id <- sprintf("enh_%06d", seq_along(enh))
    names(enh) <- enh$enhancer_id
  }
} else {
  tss <- reconstruct_tss()
  if (is.null(tss))
    stop("promoters.source = \"reconstruct\" but the GENCODE or FANTOM5 file is missing.\n",
         "Fetch them first: scripts/01_download_data.sh --refs")
  note_step("reconstructed TSSs (GENCODE + FANTOM5)", length(tss), "")
  up <- as.integer(pr$upstream %||% 300); dn <- as.integer(pr$downstream %||% 100)
  prom <- GenomicRanges::trim(GenomicRanges::promoters(tss, upstream = up,
                                                      downstream = dn + 1L))
  S4Vectors::mcols(prom)$FEAT <- sprintf("0_%s_%s",
                                         S4Vectors::mcols(prom)$gene_name %||% "NA",
                                         S4Vectors::mcols(prom)$transcript_id %||% "NA")
}

# --- Window geometry --------------------------------------------------------
up <- as.integer(pr$upstream %||% 300); dn <- as.integer(pr$downstream %||% 100)
expected_width <- up + dn + 1L
n_before <- length(prom)
prom <- prom[GenomicRanges::width(prom) == expected_width]
note_step(sprintf("windows of exactly %d bp (-%d/+%d)", expected_width, up, dn),
          length(prom), sprintf("dropped %d of other widths", n_before - length(prom)))
if (!length(prom)) stop("No promoter windows of the expected width survived.")

# TSS position within the window, strand-aware. Every position-relative-to-TSS
# number downstream derives from this one line, so derive it carefully.
#
# The window is -`up`/+`dn` around the TSS IN TRANSCRIPTION ORDER, so in genomic
# coordinates it is:
#     + strand:  (TSS - up) .. (TSS + dn)   =>  TSS = start + up
#     - strand:  (TSS - dn) .. (TSS + up)   =>  TSS = end   - up
# i.e. the TSS always sits `up` bases in from the window's 5' end, and the 5' end
# is `start` on + and `end` on -.
#
# Writing `end - dn` for the minus strand (the plus-strand form) puts the TSS
# 200 bp off on every minus-strand promoter, which silently corrupts half of
# every position-relative-to-TSS distribution. Confirmed against GENCODE: for
# transcripts shared with the authors' selection, this expression reproduces the
# annotated TSS exactly on both strands. verify/test_promoter_geometry.R asserts
# it.
strand_chr <- as.character(GenomicRanges::strand(prom))
S4Vectors::mcols(prom)$tss_position <- ifelse(
  strand_chr == "-",
  GenomicRanges::end(prom) - up,
  GenomicRanges::start(prom) + up)

# Structural check: the TSS must lie inside its own window, `up` from the 5' end
# and `dn` from the 3' end, on both strands.
d5 <- ifelse(strand_chr == "-",
             GenomicRanges::end(prom) - S4Vectors::mcols(prom)$tss_position,
             S4Vectors::mcols(prom)$tss_position - GenomicRanges::start(prom))
if (!all(d5 == up))
  stop(sprintf(paste0(
    "TSS placement is wrong for %d of %d windows: the distance from the 5' end ",
    "is not %d bp. This is the minus-strand off-by-one class of bug; fix the ",
    "tss_position expression before anything downstream uses it."),
    sum(d5 != up), length(prom), up))

prom$promoter_id <- sprintf("prom_%06d", seq_along(prom))
names(prom) <- prom$promoter_id

# --- Optional smoke-test subsample -----------------------------------------
if (!is.null(cfg$promoter_subsample) && !is.na(cfg$promoter_subsample)) {
  n_sub <- min(as.integer(cfg$promoter_subsample), length(prom))
  set.seed(as.integer(cfg$promoter_subsample_seed %||% 42))
  prom <- prom[sort(sample(seq_along(prom), n_sub))]
  note_step("promoter_subsample (SMOKE TEST)", length(prom),
            sprintf("seed %s", cfg$promoter_subsample_seed %||% 42))
  message("  NOTE: smoke-test subsample, not the full promoter set.")
}

# --- Comparison with the published count -----------------------------------
message("[STEP 2] Comparison with the source study")
expected <- as.numeric(pr$expected_tss %||% NA)
tol <- as.numeric(pr$expected_tss_tolerance %||% 0.10)
rel_diff <- NA_real_
if (is.finite(expected) && is.null(cfg$promoter_subsample)) {
  rel_diff <- (length(prom) - expected) / expected
  message(sprintf("  ours %s vs published %s  (%+.2f%%)",
                  format(length(prom), big.mark = ","),
                  format(expected, big.mark = ","), 100 * rel_diff))
  if (abs(rel_diff) > tol)
    warning(sprintf(paste0(
      "The promoter set has %d windows against the source study's %d, a %+.1f%% ",
      "difference (tolerance %.0f%%). This bounds every comparison between our ",
      "promoter-level numbers and the published ones and belongs in the README ",
      "Limitations. With promoters.source = \"authors\" the counts should agree ",
      "exactly, so a difference here means files are missing; with ",
      "\"reconstruct\" a large difference is expected and is the documented ",
      "finding that the Methods sentence under-specifies the selection."),
      length(prom), as.integer(expected), 100 * rel_diff, 100 * tol), call. = FALSE)
}

# --- Cross-check the two routes against each other -------------------------
message("[STEP 3] Cross-check")
cross <- NULL
if (identical(source_mode, "authors") && isTRUE(pr$crosscheck_reconstruction)) {
  rec <- reconstruct_tss(quiet = TRUE)
  if (!is.null(rec)) {
    # Match on TRANSCRIPT ID, not position. The authors' names carry the ENST they
    # were derived from, so an exact identifier match is interpretable where a
    # positional overlap is not: it separates "we are using a different GENCODE
    # release" from "we place the TSS differently".
    auth_tx <- S4Vectors::mcols(prom)$transcript_id
    rec_tx  <- as.character(S4Vectors::mcols(rec)$transcript_id %||% character(0))
    in_release <- auth_tx %in% rec_tx
    frac_in_release <- mean(in_release, na.rm = TRUE)

    # For the transcripts both sets know about, does our TSS agree exactly?
    idx <- match(auth_tx, rec_tx)
    ok <- !is.na(idx)
    rec_tss <- ifelse(as.character(GenomicRanges::strand(rec))[idx[ok]] == "-",
                      GenomicRanges::end(rec)[idx[ok]],
                      GenomicRanges::start(rec)[idx[ok]])
    tss_agree <- mean(rec_tss == S4Vectors::mcols(prom)$tss_position[ok], na.rm = TRUE)

    cross <- data.frame(
      n_authors = length(prom), n_reconstructed = length(rec),
      n_authors_transcripts_in_release = sum(in_release, na.rm = TRUE),
      frac_authors_transcripts_in_release = frac_in_release,
      n_shared_transcripts = sum(ok),
      frac_tss_position_agrees = tss_agree,
      stringsAsFactors = FALSE)
    message(sprintf("  %.2f%% of the authors' transcript IDs exist in this GENCODE release",
                    100 * frac_in_release))
    message(sprintf("  of the %s shared transcripts, TSS position agrees exactly in %.2f%%",
                    format(sum(ok), big.mark = ","), 100 * tss_agree))
    message(sprintf("  the reconstruction is %.2fx larger overall",
                    length(rec) / length(prom)))
    readr::write_csv(cross, tbl_path(cfg, "promoter_source_concordance.csv"))

    # The two failure modes say different things, so report them separately.
    if (frac_in_release < 0.90)
      message(sprintf(paste0(
        "  NOTE: only %.1f%% of the authors' transcript IDs are in the configured\n",
        "  GENCODE release, so the study used a DIFFERENT release. The\n",
        "  reconstruction therefore cannot serve as an independent check of their\n",
        "  selection, and its size (%.2fx) is not evidence that their filter was\n",
        "  more stringent. This is why promoters.source defaults to \"authors\".\n",
        "  See docs/decisions/promoter-annotation.md."),
        100 * frac_in_release, length(rec) / length(prom)))
    if (sum(ok) > 100 && tss_agree < 0.99)
      warning(sprintf(paste0(
        "For transcripts present in BOTH sets, our TSS position disagrees with ",
        "the authors' window geometry in %.1f%% of cases. Unlike a release ",
        "mismatch, that would be a genuine bug in how the window is placed -- ",
        "check the tss_position expression and its strand handling."),
        100 * (1 - tss_agree)), call. = FALSE)
  }
}

# --- Write -----------------------------------------------------------------
message("[STEP 4] Writing")
saveRDS(prom, cache_path(cfg, "promoters.rds"))
gr_to_bed_df <- function(gr, id_col) {
  data.frame(
    id = S4Vectors::mcols(gr)[[id_col]],
    chr = as.character(GenomicRanges::seqnames(gr)),
    start = GenomicRanges::start(gr) - 1L,   # back to 0-based BED
    end = GenomicRanges::end(gr),
    strand = as.character(GenomicRanges::strand(gr)),
    stringsAsFactors = FALSE)
}
out <- gr_to_bed_df(prom, "promoter_id")
names(out)[1] <- "promoter_id"
out$tss_position  <- S4Vectors::mcols(prom)$tss_position
out$FEAT          <- S4Vectors::mcols(prom)$FEAT
out$gene_name     <- S4Vectors::mcols(prom)$gene_name %||% NA_character_
out$transcript_id <- S4Vectors::mcols(prom)$transcript_id %||% NA_character_
data.table::fwrite(out, tbl_path(cfg, "promoter_windows.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "promoter_windows.tsv.gz"),
        " (", format(nrow(out), big.mark = ","), " promoters)")

if (!is.null(enh)) {
  saveRDS(enh, cache_path(cfg, "enhancers.rds"))
  eout <- gr_to_bed_df(enh, "enhancer_id")
  names(eout)[1] <- "enhancer_id"
  eout$FEAT <- S4Vectors::mcols(enh)$FEAT
  data.table::fwrite(eout, tbl_path(cfg, "enhancer_windows.tsv.gz"), sep = "\t")
  message("  wrote ", tbl_path(cfg, "enhancer_windows.tsv.gz"),
          " (", format(nrow(eout), big.mark = ","), " enhancer regions)")
}

waterfall <- dplyr::bind_rows(steps)
readr::write_csv(waterfall, tbl_path(cfg, "promoter_filter_waterfall.csv"))

metric_rows <- list(
  list("promoter_source", source_mode,
       "\"authors\" = the study's own committed TSS selection; \"reconstruct\" = rebuilt from GENCODE + FANTOM5"),
  list("n_promoters", length(prom), "promoter windows in the final set"),
  list("n_enhancers", if (is.null(enh)) 0L else length(enh),
       "EnhA enhancer regions carried alongside; they explain why ~19% of library fragments fall outside a promoter window"),
  list("window_width_bp", expected_width,
       sprintf("every window is exactly this wide (-%d/+%d around the TSS)", up, dn)),
  list("published_tss_count", if (is.finite(expected)) expected else NA,
       "the source study's stated TSS count"),
  list("relative_difference_vs_published",
       if (is.finite(rel_diff)) signif(rel_diff, 6) else NA,
       "(ours - published) / published; 0 means our promoter set is the published one"),
  list("n_genes", length(unique(na.omit(out$gene_name))),
       "distinct gene symbols represented"),
  list("frac_authors_transcripts_in_gencode_release_SUPPL",
       if (is.null(cross)) NA else signif(cross$frac_authors_transcripts_in_release, 6),
       "fraction of the authors' transcript IDs present in the configured GENCODE release; well below 1 means the study used a different release, so the reconstruction is not an independent check"),
  list("frac_tss_position_agrees_SUPPL",
       if (is.null(cross)) NA else signif(cross$frac_tss_position_agrees, 6),
       "for transcripts in BOTH sets, fraction where our window geometry puts the TSS exactly where GENCODE does; this one SHOULD be ~1 and is a real bug if not"),
  list("n_reconstructed_SUPPL", if (is.null(cross)) NA else cross$n_reconstructed,
       "size of the reconstruction, for reference only")
)
write_metrics(do.call(metrics_table, metric_rows),
              tbl_path(cfg, "promoter_annotation_metrics.csv"))

# --- Figures ---------------------------------------------------------------
message("[STEP 5] Figures")
waterfall$label <- factor(waterfall$label, levels = rev(waterfall$label))
p_wf <- ggplot(waterfall, aes(x = label, y = n_tss)) +
  geom_col(fill = "grey35") +
  geom_text(aes(label = format(n_tss, big.mark = ",")), hjust = -0.1, size = 3) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(title = sprintf("Promoter set: %s windows (source = %s)",
                       format(length(prom), big.mark = ","), source_mode),
       subtitle = if (is.finite(rel_diff))
         sprintf("The source study reports %s (%+.2f%%)",
                 format(expected, big.mark = ","), 100 * rel_diff) else NULL,
       x = NULL, y = "Windows remaining") +
  theme_pub()
save_plot(p_wf, "tss_filter_waterfall", "01_qc", fig_root, width = 9, height = 5)

chr_counts <- out %>% count(chr) %>%
  mutate(chr = factor(chr, levels = std_chroms)) %>% filter(!is.na(chr))
p_chr <- ggplot(chr_counts, aes(x = chr, y = n)) +
  geom_col(fill = "grey35") +
  labs(title = "Promoters per chromosome",
       subtitle = sprintf("%s promoter windows, %s genes",
                          format(nrow(out), big.mark = ","),
                          format(length(unique(na.omit(out$gene_name))), big.mark = ",")),
       x = NULL, y = "Promoters") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_chr, "promoters_per_chromosome", "01_qc", fig_root, width = 9, height = 4)

if (!is.null(cross)) {
  cc <- data.frame(
    set = factor(c("Authors' selection", "Reconstruction", "Authors' recovered\nby reconstruction"),
                 levels = c("Authors' selection", "Reconstruction",
                            "Authors' recovered\nby reconstruction")),
    n = c(cross$n_authors, cross$n_reconstructed,
          cross$n_authors_transcripts_in_release))
  p_cc <- ggplot(cc, aes(x = set, y = n, fill = set)) +
    geom_col(show.legend = FALSE) +
    geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 3.2) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    scale_fill_manual(values = c("#1B9E77", "grey70", "#7570B3")) +
    labs(title = "Promoter annotation: authoritative set vs reconstruction",
         subtitle = sprintf("Only %.1f%% of the authors' transcript IDs are in this GENCODE release: they used a different one, so the reconstruction is not an independent check",
                            100 * cross$frac_authors_transcripts_in_release),
         x = NULL, y = "Windows") +
    theme_pub()
  save_plot(p_cc, "promoter_source_concordance", "01_qc", fig_root, width = 8, height = 5)
}

message("\n04_build_promoters.R done.")
