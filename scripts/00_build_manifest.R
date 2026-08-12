#!/usr/bin/env Rscript
# ============================================================================
# 00_build_manifest.R   (system R)   --- Stage A ---
#
# Build data/geo_manifest.tsv, the acquisition registry that drives
# scripts/01_download_data.sh. One row per file the workflow needs, each with the
# URL and the exact remote byte size, so the downloader can verify completeness,
# skip finished files and resume partial ones.
#
# Only the primary count table is required. The reference rows (GENCODE, FANTOM5,
# the authors' TSS selection) are marked kind = "reference" and are fetched only by
# `01_download_data.sh --refs`.
#
# EVERY row is a public URL. Nothing in this workflow reads from another repository
# on the same machine: a fresh clone plus `01_download_data.sh --refs` is the whole
# input set. Keep it that way when adding rows.
#
# Adapted from G4_CnT_TFBS_Overlap/scripts/00_build_manifest.R, reduced to a
# single GEO series and a fixed file list -- this workflow has one input file,
# not 84 bigWigs, so there is no GSM listing to parse. `remote_size()` and the
# response caching are kept unchanged.
#
# Byte sizes are probed over the network. With --offline (or when a probe fails)
# the size is written as NA and the downloader falls back to "any non-empty file
# counts as complete", which is weaker -- so prefer an online run.
#
# Inputs:   config counts.url, promoters.{gencode,fantom5}_url,
#           experimental_g4.liftover_chain_url
# Outputs:  data/geo_manifest.tsv
#           data/reference/geo/GSE301246_series.txt   (cached probe log)
# ============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
offline <- "--offline" %in% args
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("data", "data/reference/geo")

manifest_path <- cfg$paths$manifest %||% "data/geo_manifest.tsv"
probe_log     <- file.path("data/reference/geo",
                           sprintf("%s_series.txt", cfg$counts$gse %||% "GSE301246"))

# --- 1. Declare the files ---------------------------------------------------
# `note` is a mandatory provenance field on every row, as in the hand-curated
# tables: what the file is and which numbered script consumes it.
rows <- list(
  list(
    file = basename(cfg$counts$file),
    url  = cfg$counts$url,
    kind = "counts",
    library = "MH4",
    note = paste("PARM focused-library (MH4) raw barcode counts, hg19.",
                 "One row per fragment; iPCR / pDNA / per-cell-line cDNA columns.",
                 "Consumed by 02_probe_schema.R and 03_normalize_activity.R.")
  ),
  list(
    file = basename(cfg$promoters$gencode_local),
    url  = cfg$promoters$gencode_url,
    kind = "reference",
    library = NA_character_,
    note = paste("GENCODE v19 (GRCh37/hg19) annotation GTF.",
                 "TSS source for the promoter windows in 04_build_promoters.R.")
  ),
  list(
    file = basename(cfg$promoters$fantom5_local),
    url  = cfg$promoters$fantom5_url,
    kind = "reference",
    library = NA_character_,
    note = paste("FANTOM5 CAGE peaks, hg19.",
                 "Activity filter on GENCODE TSSs, reproducing the source study's",
                 "selection, in 04_build_promoters.R.")
  )
)

# The authors' own TSS selection, committed in their preprocessing repository as
# one BED per chromosome. This is the definitive promoter annotation for this
# library -- 30,607 promoter windows of exactly 401 bp, named
# 0_<GENE>_<TRANSCRIPT>, plus 29,297 EnhA enhancer regions named 1_EnhA*.
# Using it instead of rebuilding from GENCODE+FANTOM5 makes promoter-level
# comparisons with the published work exact. See
# docs/decisions/promoter-annotation.md.
tss_base <- cfg$promoters$authors_tss_base_url
if (!is.null(tss_base)) {
  for (chrom in c(as.character(1:22), "X")) {
    rows[[length(rows) + 1L]] <- list(
      file = sprintf("tss_selection_m300_p100_chr%s.bed", chrom),
      url  = sprintf("%s/chr%s.bed", sub("/$", "", tss_base), chrom),
      kind = "reference",
      library = "tss_selection",
      note = paste0("Authors' TSS selection, chr", chrom,
                    ". 401 bp -300/+100 windows; 0_ = promoter, 1_ = EnhA enhancer.",
                    " Promoter annotation for 04_build_promoters.R.")
    )
  }
}

man <- dplyr::bind_rows(lapply(rows, function(r) as.data.frame(r, stringsAsFactors = FALSE)))

# --- 2. Probe the remote byte sizes ----------------------------------------
if (offline) {
  message("--offline given: byte sizes written as NA.")
  man$bytes <- NA_integer_
} else {
  message("Probing remote sizes for ", nrow(man), " file(s)...")
  man$bytes <- vapply(seq_len(nrow(man)), function(i) {
    sz <- remote_size(man$url[i])
    message(sprintf("  %-70s %s", man$file[i],
                    if (is.na(sz)) "size unavailable" else
                      paste0(format(round(sz / 2^20, 1), nsmall = 1), " MB")))
    as.numeric(sz)
  }, numeric(1))
}

n_missing <- sum(is.na(man$bytes))
if (n_missing)
  warning(sprintf(paste0(
    "%d of %d files have no remote byte size. The downloader can still fetch ",
    "them, but it cannot verify completeness or safely resume -- a truncated ",
    "file will look finished. Re-run this rule with network access to fill them ",
    "in."), n_missing, nrow(man)), call. = FALSE)

# --- 3. Write the manifest and the probe log -------------------------------
man <- man[, c("file", "url", "bytes", "kind", "library", "note")]
readr::write_tsv(man, manifest_path, na = "NA")
message("Wrote ", manifest_path, " (", nrow(man), " rows)")

writeLines(c(
  sprintf("# Probe log for %s, written by scripts/00_build_manifest.R", cfg$counts$gse),
  sprintf("# %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("# offline = %s", offline),
  "",
  sprintf("%s\t%s\t%s", man$file, man$bytes, man$url)
), probe_log)
message("Wrote ", probe_log)

message("\nNext: scripts/01_download_data.sh --dry-run")
