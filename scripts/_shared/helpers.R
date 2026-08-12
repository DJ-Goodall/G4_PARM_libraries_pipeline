# ============================================================================
# scripts/_shared/helpers.R
#
# Shared constants + functions for G4_PARM_libraries_pipeline.
#
# The config/path/plotting/cache/sequence/GC-background helpers are ported from
# G4_CnT_TFBS_Overlap (which generalised them from the mm10-only
# G4_Promoter_Pipeline), so the genome is always resolved from config rather than
# hard-coded. The G4Hunter functions are ported from
# G4_Promoter_Pipeline/scripts/48_strand_asymmetry.R -- specifically the SIGNED
# SLIDING MAXIMUM, not the window mean (see the note above g4_hunter_max).
#
# Additions written for this workflow: the count-table column discovery helpers,
# the PARM normalisation, the strand-class constants, and the degenerate-table
# detectors.
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(dplyr)
  library(stringr)
})

# Null-coalescing operator (base R has none before 4.4)
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# Config + path helpers
# ---------------------------------------------------------------------------
load_config <- function(config_path = "config/config.yaml") {
  if (!requireNamespace("yaml", quietly = TRUE))
    stop("Package 'yaml' is required to read config.yaml")
  if (!file.exists(config_path))
    stop("Config not found: ", config_path,
         "\nThe Snakefile writes config/config.effective.yaml on every run; ",
         "if you are calling this script by hand, pass config/config.yaml.")
  cfg <- yaml::read_yaml(config_path)
  # yaml sequences come back as R lists; coerce the ones used as character
  # vectors (seqname indexing, factor levels) so downstream code is robust.
  for (g in names(cfg$genomes)) {
    cfg$genomes[[g]]$std_chroms <- as.character(unlist(cfg$genomes[[g]]$std_chroms))
  }
  cfg$cell_lines <- as.character(unlist(cfg$cell_lines))
  for (k in c("g4_class_levels", "topology_levels")) {
    if (!is.null(cfg$visualization[[k]]))
      cfg$visualization[[k]] <- as.character(unlist(cfg$visualization[[k]]))
  }
  if (!is.null(cfg$counts$pdna_columns))
    cfg$counts$pdna_columns <- as.character(unlist(cfg$counts$pdna_columns))
  if (!is.null(cfg$statistics$covariates))
    cfg$statistics$covariates <- as.character(unlist(cfg$statistics$covariates))
  if (!is.null(cfg$pqsfinder$strands))
    cfg$pqsfinder$strands <- as.character(unlist(cfg$pqsfinder$strands))
  # YAML parses 1e-4 as a STRING, not a number. Any threshold written in
  # scientific notation must be coerced at the point of use; these are the ones
  # this workflow currently has.
  for (p in list(c("statistics", "padj_threshold"),
                 c("normalization", "pseudocount_quantile"),
                 c("g4hunter", "threshold_fpr"))) {
    v <- cfg[[p[1]]][[p[2]]]
    if (!is.null(v) && is.character(v)) cfg[[p[1]]][[p[2]]] <- as.numeric(v)
  }
  cfg
}

ensure_dirs <- function(...) {
  for (d in c(...)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  invisible(NULL)
}

# Run `expr` with stdout discarded, and return its value. For silencing chatty
# C++ back-ends (pqsfinder prints two lines per call) around a long loop.
# message()/warning() go to stderr and are unaffected, so progress reporting and
# every gate still reach the log. The sink is released by on.exit even if `expr`
# throws, which is why this is a function and not two bare sink() calls.
with_quiet_stdout <- function(expr) {
  con <- file(nullfile(), open = "wt")
  sink(con, type = "output")
  on.exit({
    if (sink.number() > 0) sink(type = "output")
    close(con)
  }, add = TRUE)
  force(expr)
}

# Canonical output paths, so no script has to know the layout.
tbl_path <- function(cfg, ...) file.path(cfg$paths$tables %||% "results/tables", ...)
cache_path <- function(cfg, ...) file.path(cfg$paths$cache %||% "cache", ...)

# ---------------------------------------------------------------------------
# Reference-data downloads
# ---------------------------------------------------------------------------
# Every reference file the workflow fetches from R comes through here. (The
# primary count table is fetched by scripts/01_download_data.sh instead, so the
# manifest+curl route stays the single source of truth for that one file.)
#
# utils::download.file() honours options("timeout"), which defaults to 60 and is
# a limit on the WHOLE TRANSFER, not on idle time. Any file that takes longer
# than a minute to move therefore can never complete, at any link speed. curl's
# multi interface has no such cap and resumes from a partial file.
#
# The download lands in <dest>.part and is renamed only once curl reports the
# transfer complete, so file.exists(dest) always means "whole file". A failed
# attempt deliberately LEAVES the .part behind: the next run continues from where
# it stopped instead of starting over.
fetch_url <- function(url, dest, what = basename(dest), resume = TRUE,
                      quiet = FALSE, min_bytes = 0) {
  if (file.exists(dest) && file.size(dest) >= min_bytes && file.size(dest) > 0)
    return(TRUE)
  ensure_dirs(dirname(dest))
  part <- paste0(dest, ".part")
  if (!isTRUE(resume) && file.exists(part)) unlink(part)
  if (file.exists(part) && isTRUE(resume))
    message("  resuming ", what, " from ", round(file.size(part) / 2^20, 1), " MB")

  ok <- FALSE
  if (requireNamespace("curl", quietly = TRUE)) {
    # NB: the timeout argument is `multi_timeout` (default Inf); passing
    # `timeout =` would silently land in ... and do nothing.
    res <- tryCatch(
      curl::multi_download(url, part, resume = isTRUE(resume), progress = !quiet),
      error = function(e) { message("  ", conditionMessage(e)); NULL })
    if (!is.null(res)) {
      # curl marks a transfer failed when the server declared a Content-Length
      # and fewer bytes arrived, so success is a sound completeness signal.
      ok <- isTRUE(res$success[1]) && res$status_code[1] %in% c(200, 206)
      if (!ok) message("  HTTP ", res$status_code[1], " ",
                       res$error[1] %||% "transfer did not complete")
    }
  } else {
    old <- options(timeout = max(getOption("timeout"), 7200))
    on.exit(options(old), add = TRUE)
    ok <- tryCatch({ utils::download.file(url, part, quiet = quiet, mode = "wb"); TRUE },
                   error = function(e) { message("  ", conditionMessage(e)); FALSE })
  }

  if (!ok || !file.exists(part)) return(FALSE)
  if (file.size(part) < min_bytes) {
    message("  ", what, " is only ", file.size(part), " bytes (expected at least ",
            min_bytes, "); treating as failed")
    return(FALSE)
  }
  if (file.exists(dest)) unlink(dest)
  isTRUE(file.rename(part, dest))
}

# Byte size of a remote file, from the HTTP headers. Used by rule 00 so the
# downloader can verify, skip and resume. Returns NA when unavailable.
remote_size <- function(url) {
  out <- tryCatch(
    system2("curl", c("-sIL", "--max-time", "30", shQuote(url)),
            stdout = TRUE, stderr = FALSE),
    error = function(e) character(0))
  hits <- grep("^[Cc]ontent-[Ll]ength:", out, value = TRUE)
  if (!length(hits)) return(NA_integer_)
  # A redirect chain gives several headers; the last one is the real payload.
  suppressWarnings(as.numeric(sub("^[^:]+:\\s*", "", tail(hits, 1))))
}

# ---------------------------------------------------------------------------
# Genome accessors -- everything genome-specific resolves through here, so
# adding a build is a config edit rather than a code change. `genome_name` is
# always a REQUIRED argument: the sibling pipeline's get_sequences() defaulted to
# mm10 and that default is exactly how a wrong-genome bug hides.
# ---------------------------------------------------------------------------
# BSgenome and TxDb packages export an object whose name equals the package
# name, so getExportedValue(pkg, pkg) retrieves it without library().
.load_named_object <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is required by config genomes but is not installed.\n",
         "Install with: Rscript envs/install_r_packages.R")
  getExportedValue(pkg, pkg)
}

genome_config <- function(cfg, genome_name) {
  gc_ <- cfg$genomes[[genome_name]]
  if (is.null(gc_)) stop("Genome '", genome_name, "' is not declared in config$genomes")
  gc_$name <- genome_name
  gc_
}

get_bsgenome <- function(cfg, genome_name) {
  .load_named_object(genome_config(cfg, genome_name)$bsgenome)
}

get_txdb <- function(cfg, genome_name) {
  .load_named_object(genome_config(cfg, genome_name)$txdb)
}

# Named integer vector of chromosome lengths, restricted to the config's
# std_chroms.
genome_chrom_sizes <- function(cfg, genome_name) {
  gcfg <- genome_config(cfg, genome_name)
  sl <- GenomeInfoDb::seqlengths(get_bsgenome(cfg, genome_name))
  missing <- setdiff(gcfg$std_chroms, names(sl))
  if (length(missing))
    stop("std_chroms not present in ", gcfg$bsgenome, ": ", paste(missing, collapse = ", "))
  sl[gcfg$std_chroms]
}

# ---------------------------------------------------------------------------
# Count-table column discovery
# ---------------------------------------------------------------------------
# The MH4 deposit's exact column names are documented nowhere, so nothing
# hard-codes them: every stage discovers columns from the header with these
# helpers and rule 02 fails loudly if a configured cell line has none. The file
# also carries LNCaP / HCT116 / MCF7 / HEK293 and the HeatShock / Nutlin3a / PMA
# arms; the `_B[0-9]+$` anchor is what keeps "K562_B1" in and
# "K562_HeatShock_B1" out.
replicate_columns <- function(header, cell, pattern = "^%s_B[0-9]+$") {
  grep(sprintf(pattern, cell), header, value = TRUE)
}

# Named list: cell line -> its replicate columns, for the configured cell lines.
# `strict = TRUE` stops when any configured line has no columns.
discover_replicates <- function(header, cfg, strict = TRUE) {
  pat <- cfg$counts$replicate_pattern %||% "^%s_B[0-9]+$"
  out <- lapply(cfg$cell_lines, function(cl) replicate_columns(header, cl, pat))
  names(out) <- cfg$cell_lines
  empty <- names(out)[lengths(out) == 0]
  if (length(empty) && strict)
    stop("No replicate columns matched for cell line(s): ", paste(empty, collapse = ", "),
         "\nPattern: ", pat,
         "\nColumns present: ", paste(header, collapse = ", "))
  out
}

# ---------------------------------------------------------------------------
# PARM normalisation
# ---------------------------------------------------------------------------
# Mirrors vansteensellab/PARM_preprocessing_pipeline scripts/normalize_counts.py:
#
#   rpm(col) = col / sum(col) * 1e6
#   ratio    = rpm(cell_Bn) / rpm(norm_col) + Q01
#   Q01      = 0.1 quantile of that replicate's NON-ZERO ratios   ("AUTO")
#   activity = mean over replicates of log2(ratio)
#
# The `norm_col >= threshold` filter is applied by the CALLER before this runs,
# because upstream applies it before computing any RPM -- the column sums, and
# therefore every RPM value, depend on which rows survive.
rpm <- function(x) {
  s <- sum(x, na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(rep(NA_real_, length(x)))
  x / s * 1e6
}

# Pseudocount for one replicate: the 0.1 quantile of its non-zero ratios.
auto_pseudocount <- function(ratio, q = 0.1) {
  r <- ratio[is.finite(ratio) & ratio != 0]
  if (!length(r)) return(NA_real_)
  as.numeric(stats::quantile(r, probs = q, names = FALSE))
}

# Per-replicate log2 ratio. Returns a numeric vector the length of the input.
normalize_replicate <- function(counts, norm_counts, pseudocount = "AUTO",
                                q = 0.1) {
  ratio <- rpm(counts) / rpm(norm_counts)
  pc <- if (identical(pseudocount, "AUTO")) auto_pseudocount(ratio, q) else
    as.numeric(pseudocount)
  if (!is.finite(pc))
    stop("Pseudocount could not be determined (no non-zero ratios in this replicate).")
  log2(ratio + pc)
}

# Fragment activity for one cell line: mean over its replicates of the per-
# replicate log2 ratio. `rep_counts` is a list/data.frame of replicate count
# vectors. Also returns the pseudocount actually used per replicate, because it
# is a per-replicate quantity that belongs in the QC table.
fragment_activity <- function(rep_counts, norm_counts, pseudocount = "AUTO",
                             q = 0.1) {
  mats <- lapply(rep_counts, function(x)
    normalize_replicate(x, norm_counts, pseudocount, q))
  pcs <- vapply(rep_counts, function(x)
    if (identical(pseudocount, "AUTO"))
      auto_pseudocount(rpm(x) / rpm(norm_counts), q) else as.numeric(pseudocount),
    numeric(1))
  list(activity = rowMeans(do.call(cbind, mats), na.rm = TRUE),
       pseudocounts = pcs)
}

# ---------------------------------------------------------------------------
# G4Hunter
# ---------------------------------------------------------------------------
# Per-base G4Hunter values: run-length encode, score G-runs +min(len,4) and
# C-runs -min(len,4), everything else 0, then expand back to per-base.
g4_hunter_bases <- function(seq_str) {
  if (is.na(seq_str) || nchar(seq_str) == 0) return(NULL)
  chars <- strsplit(toupper(seq_str), "")[[1]]
  r <- rle(chars)
  val <- ifelse(r$values == "G",  pmin(r$lengths, 4L),
         ifelse(r$values == "C", -pmin(r$lengths, 4L), 0L))
  rep(val, r$lengths)
}

# The window MEAN. Kept ONLY as a labelled dilution control, never as the
# statistic: averaging over a 200-600 bp fragment dilutes a ~25 nt motif to
# nothing. Measured Spearman against pqsfinder score in a sibling pipeline was
# 0.0004 for this and 0.635 for the sliding max below.
#
# Note also that reverse-complementing maps every G-run of length L to a C-run of
# length L at a mirrored position: rle lengths are preserved, the value flips
# sign, and mean() is order-invariant. So g4_hunter_mean(revcomp(s)) ==
# -g4_hunter_mean(s) EXACTLY, which is why there is no reverse pass anywhere in
# this workflow -- the sign already answers "which strand is G-rich".
g4_hunter_mean <- function(seq_str) {
  s <- g4_hunter_bases(seq_str)
  if (is.null(s)) return(NA_real_)
  m <- mean(s, na.rm = TRUE)
  if (is.nan(m)) NA_real_ else m
}

# The signed sliding-window MAXIMUM -- this is the G4Hunter statistic the
# published 1.2/1.5 cutoffs are defined against, and the one this workflow uses.
# Because it is an extreme-value statistic over many overlapping windows, its
# null distribution depends on sequence length, so the threshold is CALIBRATED
# per genome and length (rule 14) rather than taken from the literature.
g4_hunter_max <- function(seq_str, win = 25L) {
  s <- g4_hunter_bases(seq_str)
  if (is.null(s)) return(NA_real_)
  n <- length(s)
  if (n < win) {
    m <- mean(s, na.rm = TRUE)
    return(if (is.nan(m)) NA_real_ else m)
  }
  # Rolling mean via cumulative sum: O(n) rather than O(n * win).
  cs   <- c(0, cumsum(s))
  roll <- (cs[(win + 1L):(n + 1L)] - cs[1L:(n - win + 1L)]) / win
  if (!length(roll) || all(is.na(roll))) return(NA_real_)
  # Signed extreme: keep whichever of the G-rich / C-rich peaks is larger in
  # magnitude, so the sign remains an honest "which strand is G-rich" call.
  hi <- max(roll, na.rm = TRUE); lo <- min(roll, na.rm = TRUE)
  if (abs(hi) >= abs(lo)) hi else lo
}

g4_hunter_score <- g4_hunter_max

# ---------------------------------------------------------------------------
# Sequences
# ---------------------------------------------------------------------------
# `genome` is required. Ranges are expected to be strand-"*" for this workflow:
# every G4 coordinate is genomic-forward and strand travels as a column, because
# strand-aware getSeq() plus forward-orientation coordinate arithmetic is exactly
# how a sibling pipeline mirrored every minus-strand G4 position.
get_sequences <- function(gr, genome) {
  seqs <- BSgenome::getSeq(genome, gr)
  if (!is.null(names(gr))) names(seqs) <- names(gr)
  seqs
}

write_fasta <- function(dna_string_set, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  Biostrings::writeXStringSet(dna_string_set, filepath = path, format = "fasta")
  invisible(path)
}

gc_fraction <- function(dna_string_set) {
  as.numeric(Biostrings::letterFrequency(dna_string_set, "GC", as.prob = TRUE))
}

# Build a GRanges from a BED-style data frame (0-based, half-open) defensively:
# normalise the chromosome prefix, order start/end, clamp to >= 1, drop
# scaffolds absent from the genome, trim to chromosome bounds, drop zero-width.
# Ported from G4_mpra_pipeline/workflow/scripts/R/03_extract_sequences.R.
bed_to_granges <- function(df, genome, chr_col = "chr", start_col = "start",
                           end_col = "end", keep_cols = character(0),
                           stranded = FALSE, strand_col = "strand") {
  chr <- as.character(df[[chr_col]])
  chr <- ifelse(grepl("^chr", chr, ignore.case = TRUE), sub("^CHR", "chr", chr),
                paste0("chr", chr))
  s <- pmin(df[[start_col]], df[[end_col]])
  e <- pmax(df[[start_col]], df[[end_col]])
  s <- pmax(s, 0)
  e <- pmax(e, s + 1)
  gr <- GenomicRanges::GRanges(
    seqnames = chr,
    ranges   = IRanges::IRanges(start = as.integer(s) + 1L,  # 0-based BED -> 1-based
                                end   = as.integer(e)),
    strand   = if (stranded) ifelse(df[[strand_col]] %in% c("+", "-"),
                                    df[[strand_col]], "*") else "*")
  for (k in keep_cols) S4Vectors::mcols(gr)[[k]] <- df[[k]]
  ok <- as.character(GenomicRanges::seqnames(gr)) %in%
    GenomeInfoDb::seqlevels(genome)
  if (any(!ok)) message("  dropping ", sum(!ok), " range(s) on sequences absent from the genome")
  gr <- gr[ok]
  gr <- GenomeInfoDb::keepSeqlevels(gr, unique(as.character(GenomicRanges::seqnames(gr))),
                                    pruning.mode = "coarse")
  GenomeInfoDb::seqlengths(gr) <-
    GenomeInfoDb::seqlengths(genome)[GenomeInfoDb::seqlevels(gr)]
  n0 <- length(gr)
  gr <- GenomicRanges::trim(gr)
  gr <- gr[GenomicRanges::width(gr) > 0]
  if (length(gr) < n0) message("  dropped ", n0 - length(gr), " range(s) after trimming to chromosome bounds")
  gr
}

# Drop windows that would run off the end of a chromosome (getSeq() errors on
# out-of-bounds ranges).
drop_out_of_bounds <- function(gr, chrom_sizes) {
  GenomeInfoDb::seqlengths(gr) <- chrom_sizes[GenomeInfoDb::seqlevels(gr)]
  ok <- GenomicRanges::start(gr) >= 1 &
    GenomicRanges::end(gr) <= GenomeInfoDb::seqlengths(gr)[as.character(GenomicRanges::seqnames(gr))]
  if (any(!ok)) message("Dropping ", sum(!ok), " window(s) outside chromosome bounds.")
  gr[ok]
}

# ---------------------------------------------------------------------------
# GC-matched random genomic background
# ---------------------------------------------------------------------------
# Samples random genomic windows of the same width, excludes anything
# overlapping `exclude` (the real fragments) and any window containing N, then
# resamples so the background GC distribution matches the foreground GC
# distribution quantile-bin for quantile-bin.
#
# This is the load-bearing control here: G4-forming sequence is extremely
# GC-rich and GC content independently predicts promoter activity, so an
# unmatched background makes any G4 effect look larger than it is -- while an
# over-aggressive match can remove the signal entirely. That is why rule 11
# builds BOTH arms; only the pair distinguishes the two readings.
build_gc_matched_background <- function(fg_seqs, genome, chrom_sizes, width,
                                        n = 20000L, gc_bins = 20L, seed = 42L,
                                        exclude = NULL, pool_factor = 6L) {
  fg_gc <- gc_fraction(fg_seqs)

  set.seed(seed)
  pool_n <- as.integer(n) * as.integer(pool_factor)
  chr_choice <- sample(names(chrom_sizes), pool_n, replace = TRUE,
                       prob = as.numeric(chrom_sizes) / sum(as.numeric(chrom_sizes)))
  max_start  <- as.numeric(chrom_sizes[chr_choice]) - width - 1
  starts     <- floor(runif(pool_n) * max_start) + 1
  pool <- GenomicRanges::GRanges(
    seqnames = chr_choice,
    ranges   = IRanges::IRanges(start = as.integer(starts), width = width),
    strand   = "*")
  if (!is.null(exclude) && length(exclude) > 0)
    pool <- pool[!IRanges::overlapsAny(pool, exclude, ignore.strand = TRUE)]
  if (length(pool) == 0) stop("GC-matched background: sampling pool is empty.")

  names(pool) <- sprintf("pool_%d", seq_along(pool))
  pool_seqs <- get_sequences(pool, genome)
  pool_ok   <- as.numeric(Biostrings::letterFrequency(pool_seqs, "N")) == 0
  pool      <- pool[pool_ok]; pool_seqs <- pool_seqs[pool_ok]
  pool_gc   <- gc_fraction(pool_seqs)

  brks <- unique(quantile(fg_gc, probs = seq(0, 1, length.out = gc_bins + 1),
                          na.rm = TRUE))
  fg_bin   <- findInterval(fg_gc, brks, rightmost.closed = TRUE, all.inside = TRUE)
  pool_bin <- findInterval(pool_gc, brks, rightmost.closed = TRUE, all.inside = TRUE)
  target   <- round(n * (table(factor(fg_bin, levels = seq_len(length(brks) - 1))) /
                           length(fg_bin)))
  sel_idx <- unlist(lapply(seq_len(length(brks) - 1), function(b) {
    avail <- which(pool_bin == b)
    take  <- min(length(avail), target[[as.character(b)]])
    if (take > 0) sample(avail, take) else integer(0)
  }))
  bg <- pool[sel_idx]
  bg_seqs <- pool_seqs[sel_idx]
  names(bg) <- names(bg_seqs) <- sprintf("bg_%06d", seq_along(bg_seqs))
  list(ranges = bg, seqs = bg_seqs)
}

# Unmatched arm: random N-free windows of the same width, no GC resampling.
build_unmatched_background <- function(genome, chrom_sizes, width, n = 20000L,
                                       seed = 42L, exclude = NULL) {
  set.seed(seed)
  pool_n <- as.integer(n) * 2L
  chr_choice <- sample(names(chrom_sizes), pool_n, replace = TRUE,
                       prob = as.numeric(chrom_sizes) / sum(as.numeric(chrom_sizes)))
  starts <- floor(runif(pool_n) * (as.numeric(chrom_sizes[chr_choice]) - width - 1)) + 1
  pool <- GenomicRanges::GRanges(
    seqnames = chr_choice,
    ranges   = IRanges::IRanges(start = as.integer(starts), width = width),
    strand   = "*")
  if (!is.null(exclude) && length(exclude) > 0)
    pool <- pool[!IRanges::overlapsAny(pool, exclude, ignore.strand = TRUE)]
  names(pool) <- sprintf("un_%d", seq_along(pool))
  seqs <- get_sequences(pool, genome)
  ok <- as.numeric(Biostrings::letterFrequency(seqs, "N")) == 0
  pool <- pool[ok]; seqs <- seqs[ok]
  keep <- seq_len(min(n, length(pool)))
  pool <- pool[keep]; seqs <- seqs[keep]
  names(pool) <- names(seqs) <- sprintf("un_%06d", seq_along(seqs))
  list(ranges = pool, seqs = seqs)
}

# ---------------------------------------------------------------------------
# pqsfinder
# ---------------------------------------------------------------------------
# Scan ONE sequence on ONE strand and return every hit, with positions still
# relative to the sequence (the caller adds the genomic offset, because only the
# caller knows it).
#
# pqsfinder is called once per strand and never with strand = "*": "*" merges the
# two strands and makes the template / non-template classification -- the whole
# point of this workflow -- impossible to recover.
scan_pqs_one <- function(seq, seq_id, strand, min_score = 47L, max_len = 50L,
                         max_bulges = 3L, max_mismatches = 3L, max_defects = 3L,
                         overlapping = FALSE, min_seq_length = 15L) {
  empty <- data.frame(
    seq_id = character(0), motif_start = integer(0), motif_end = integer(0),
    motif_width = integer(0), motif_score = integer(0),
    motif_strand = character(0), motif_sequence = character(0),
    n_tetrads = integer(0), loop1_len = integer(0), loop2_len = integer(0),
    loop3_len = integer(0), stringsAsFactors = FALSE)
  # pqsfinder must be ATTACHED, not merely installed: its C++ layer constructs the
  # result by calling PQSViews() unqualified, so `pqsfinder::pqsfinder()` from a
  # script that only namespaces it fails with `could not find function "PQSViews"`.
  # The tryCatch below would turn that into an empty result on every sequence, and
  # the caller would report "pqsfinder returned no hits" after a full-length scan --
  # a missing library() call presented as a scientific finding. Fail here instead.
  if (!"package:pqsfinder" %in% search())
    stop("scan_pqs_one() requires library(pqsfinder) to be attached, not just ",
         "installed: pqsfinder's result constructor calls PQSViews() unqualified.")
  dna <- if (methods::is(seq, "DNAString")) seq else Biostrings::DNAString(as.character(seq))
  if (Biostrings::nchar(dna) < min_seq_length) return(empty)
  # NOTE ON QUIETING pqsfinder: it prints "Searching on sense strand... / Search
  # status: finished" from C++ on every call, and `verbose = FALSE` does not
  # silence the C++ side. Do NOT try to wrap this call in capture.output() -- the
  # assignment does not propagate out of capture.output's evaluation frame, so the
  # result is silently NULL and every scan returns zero hits. The stdout sink
  # belongs in the CALLER, around the whole loop (see with_quiet_stdout() and its
  # use in 12_scan_pqs.R); message() writes to stderr and survives it.
  pv <- tryCatch(
    pqsfinder::pqsfinder(dna, strand = strand, min_score = min_score,
                         overlapping = overlapping, max_len = max_len,
                         max_bulges = max_bulges, max_mismatches = max_mismatches,
                         max_defects = max_defects, verbose = FALSE),
    error = function(e) NULL)
  if (is.null(pv) || length(pv) == 0) return(empty)
  md <- S4Vectors::elementMetadata(pv)
  # PQSViews are views on the sequence we handed in, so `as.character(pv)` is the
  # GENOMIC-FORWARD subsequence on both strands -- verified directly: scanning a
  # C-rich forward sequence with strand = "-" returns the C-rich forward text, not
  # its reverse complement. Coordinates are in the forward frame too, which is why
  # the caller's `region_start + motif_start - 1` mapping needs no strand branch.
  #
  # We store the motif on ITS OWN strand (G-rich for both), because that is what
  # every consumer means by "the motif": G4ShapePredictor is trained on G-rich
  # sequence and would classify topology from a C-rich string without complaint,
  # and DeepG4's PQS arm has the same requirement. The genomic-forward text stays
  # recoverable as reverseComplement(motif_sequence) for a minus-strand hit, which
  # is exactly the comparison 12_scan_pqs.R makes against the genome.
  seqs <- unname(as.character(pv))
  if (identical(strand, "-"))
    seqs <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(seqs)))
  data.frame(
    seq_id         = seq_id,
    motif_start    = as.integer(BiocGenerics::start(pv)),
    motif_end      = as.integer(BiocGenerics::end(pv)),
    motif_width    = as.integer(BiocGenerics::width(pv)),
    motif_score    = as.integer(md$score),
    # The strand we ASKED for, not what the object reports: pqsfinder's own
    # strand column is relative to the sequence handed in, and we hand in
    # genomic-forward sequence one strand at a time, so `strand` is the genomic
    # strand by construction.
    motif_strand   = strand,
    motif_sequence = seqs,   # G-rich, on motif_strand (see note above)
    n_tetrads      = as.integer(md$nt),
    loop1_len      = as.integer(md$ll1),
    loop2_len      = as.integer(md$ll2),
    loop3_len      = as.integer(md$ll3),
    stringsAsFactors = FALSE)
}

# Greedy score-first collapse of overlapping PQS registers within a strand and
# sequence. pqsfinder can report several overlapping registers of one physical
# quadruplex; keeping them all would count one G4 many times.
collapse_pqs <- function(df) {
  if (nrow(df) <= 1) return(df)
  out <- vector("list", nrow(df))
  k <- 0L
  for (s in unique(df$motif_strand)) {
    sub <- df[df$motif_strand == s, , drop = FALSE]
    sub <- sub[order(-sub$motif_score, sub$motif_start), , drop = FALSE]
    taken_start <- integer(0); taken_end <- integer(0)
    for (i in seq_len(nrow(sub))) {
      st <- sub$motif_start[i]; en <- sub$motif_end[i]
      if (length(taken_start) && any(st <= taken_end & en >= taken_start)) next
      taken_start <- c(taken_start, st); taken_end <- c(taken_end, en)
      k <- k + 1L; out[[k]] <- sub[i, , drop = FALSE]
    }
  }
  res <- dplyr::bind_rows(out[seq_len(k)])
  res[order(res$seq_id, res$motif_start), , drop = FALSE]
}

# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------
theme_pub <- function(base_size = 11) {
  cowplot::theme_cowplot(font_size = base_size) +
    theme(
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text       = element_text(face = "bold"),
      panel.grid.major = element_line(colour = "grey94", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold", size = base_size + 1),
      plot.subtitle    = element_text(colour = "grey30", size = base_size - 1),
      legend.position  = "right"
    )
}

# save_plot writes PDF (cairo) + PNG (300 dpi) into <fig_root>/<subdir>/
save_plot <- function(plot_obj, filename, subdir, fig_root, width = 8, height = 6) {
  dir_path <- file.path(fig_root, subdir)
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir_path, paste0(filename, ".pdf")), plot_obj,
         width = width, height = height, device = grDevices::cairo_pdf)
  ggsave(file.path(dir_path, paste0(filename, ".png")), plot_obj,
         width = width, height = height, dpi = 300, device = "png")
  invisible(plot_obj)
}

save_base_plot <- function(plot_fn, filename, subdir, fig_root, width = 8, height = 6) {
  dir_path <- file.path(fig_root, subdir)
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  pdf(file.path(dir_path, paste0(filename, ".pdf")), width = width, height = height)
  plot_fn(); dev.off()
  png(file.path(dir_path, paste0(filename, ".png")),
      width = width, height = height, units = "in", res = 300)
  plot_fn(); dev.off()
}

cache_or_build <- function(cache_file, expr, rebuild = FALSE) {
  if (!rebuild && file.exists(cache_file)) {
    message("Loading cached object: ", cache_file)
    return(readRDS(cache_file))
  }
  obj <- base::force(expr)
  dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, cache_file)
  message("Cached to: ", cache_file)
  obj
}

# ---------------------------------------------------------------------------
# Levels / labels / palette triples
# ---------------------------------------------------------------------------
# Resolved from config so ordering and colour are identical in every figure, and
# so a class with zero rows is not silently dropped from a legend.
g4_class_levels <- function(cfg)
  cfg$visualization$g4_class_levels %||% c("none", "template", "nontemplate", "both")

g4_class_labels <- function(cfg) {
  lv <- g4_class_levels(cfg)
  lab <- unlist(cfg$visualization$g4_class_labels %||% setNames(as.list(lv), lv))
  setNames(as.character(lab[lv]), lv)
}

g4_class_palette <- function(cfg) {
  lv <- g4_class_levels(cfg)
  pal <- unlist(cfg$visualization$g4_class_palette %||% list())
  out <- setNames(rep("grey70", length(lv)), lv)
  out[names(pal)[names(pal) %in% lv]] <- pal[names(pal) %in% lv]
  out
}

topology_levels <- function(cfg)
  cfg$visualization$topology_levels %||%
    c("parallel", "antiparallel", "hybrid", "mixed", "no_canonical_PQS")

topology_labels <- function(cfg) {
  lv <- topology_levels(cfg)
  lab <- unlist(cfg$visualization$topology_labels %||% setNames(as.list(lv), lv))
  setNames(as.character(lab[lv]), lv)
}

topology_palette <- function(cfg) {
  lv <- topology_levels(cfg)
  pal <- unlist(cfg$visualization$topology_palette %||% list())
  out <- setNames(rep("grey70", length(lv)), lv)
  out[names(pal)[names(pal) %in% lv]] <- pal[names(pal) %in% lv]
  out
}

cell_palette <- function(cfg) {
  pal <- unlist(cfg$cell_palette %||% list())
  cl <- cfg$cell_lines
  out <- setNames(scales::hue_pal()(length(cl)), cl)
  out[names(pal)[names(pal) %in% cl]] <- pal[names(pal) %in% cl]
  out
}

cell_labels <- function(cfg) {
  lab <- unlist(cfg$cell_labels %||% list())
  cl <- cfg$cell_lines
  out <- setNames(cl, cl)
  out[names(lab)[names(lab) %in% cl]] <- lab[names(lab) %in% cl]
  out
}

# ---------------------------------------------------------------------------
# Statistics helpers
# ---------------------------------------------------------------------------
# Rows accumulate into a list and are bound once; every test is wrapped so one
# degenerate stratum cannot kill a whole table. BH is appended as `padj`, and
# an effect size sits beside every p-value -- a p-value alone is not reportable
# in this workflow.
safe_test <- function(expr, default = NA_real_) {
  suppressWarnings(tryCatch(expr, error = function(e) default))
}

add_padj <- function(df, p_col = "p_value", out_col = "padj") {
  if (!nrow(df) || !p_col %in% names(df)) return(df)
  df[[out_col]] <- stats::p.adjust(df[[p_col]], method = "BH")
  df
}

# Cohen's d for two independent samples, pooled SD.
cohens_d <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  sp <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) /
               (length(x) + length(y) - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(x) - mean(y)) / sp
}

# Cohen's d for a paired difference vector.
cohens_dz <- function(d) {
  d <- d[is.finite(d)]
  if (length(d) < 2) return(NA_real_)
  s <- sd(d)
  if (!is.finite(s) || s == 0) return(NA_real_)
  mean(d) / s
}

# Intraclass correlation from a merMod, i.e. the share of variance the random
# intercept explains. Reported beside every within-promoter model because it says
# how much work the (1 | promoter_id) term is doing.
lmm_icc <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  if (!nrow(vc)) return(NA_real_)
  vc$vcov[1] / sum(vc$vcov)
}

# ---------------------------------------------------------------------------
# Degenerate-table detectors
# ---------------------------------------------------------------------------
# Each of these names a pathology that a sibling pipeline actually shipped. A
# table that reads 100% in every row, or a p-value of ~1e-243, is prima facie
# evidence of a construction artefact rather than a finding -- so warn loudly
# rather than emit a table that cannot say anything.
warn_if_constant <- function(x, what, extra = "") {
  x <- x[!is.na(x)]
  if (length(x) > 1 && length(unique(x)) == 1) {
    warning(sprintf(paste0(
      "%s takes the single value %s in every one of %d rows. That is the ",
      "signature of a construction artefact, not a result. %s"),
      what, format(x[1]), length(x), extra), call. = FALSE)
    return(TRUE)
  }
  FALSE
}

warn_if_all_extreme <- function(pct, what, extra = "") {
  pct <- pct[!is.na(pct)]
  if (length(pct) && (all(pct == 100) || all(pct == 0))) {
    warning(sprintf(paste0(
      "%s is %s in EVERY row (n = %d). The classification is not ",
      "discriminating -- check that findOverlaps() was called with ",
      "ignore.strand = TRUE and that the threshold is applied to the right ",
      "column. %s"), what, if (all(pct == 100)) "100%%" else "0%%",
      length(pct), extra), call. = FALSE)
    return(TRUE)
  }
  FALSE
}

warn_if_class_missing <- function(x, levels_expected, what) {
  present <- unique(as.character(x[!is.na(x)]))
  missing <- setdiff(levels_expected, present)
  if (length(missing)) {
    warning(sprintf(paste0(
      "%s has zero rows in class(es): %s. Downstream figures will show an ",
      "empty stratum; check the classification logic before interpreting ",
      "them."), what, paste(missing, collapse = ", ")), call. = FALSE)
    return(TRUE)
  }
  FALSE
}

# ---------------------------------------------------------------------------
# QC metrics tables
# ---------------------------------------------------------------------------
# The house shape: two columns `metric`/`value`, plus an optional third `note`
# explaining each metric in prose. A `_SUPPL` suffix marks a metric that is
# reported but explicitly not headline.
metrics_table <- function(...) {
  rows <- list(...)
  dplyr::bind_rows(lapply(rows, function(r)
    data.frame(metric = r[[1]], value = as.character(r[[2]]),
               note = if (length(r) >= 3) r[[3]] else NA_character_,
               stringsAsFactors = FALSE)))
}

write_metrics <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(df, path)
  message("Wrote ", path, " (", nrow(df), " metrics)")
  invisible(path)
}
