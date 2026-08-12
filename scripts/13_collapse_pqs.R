#!/usr/bin/env Rscript
# ============================================================================
# 13_collapse_pqs.R   (system R)   --- Stage C ---
#
# Collapse overlapping PQS registers into one call per physical quadruplex.
#
# pqsfinder can report several overlapping registers for a single G4: the same
# G-runs can be read with different loop assignments, each scoring separately.
# Left as-is, one physical quadruplex is counted many times, which inflates
# per-fragment G4 counts and biases every count-based covariate. The collapse is
# greedy and score-first within a strand and region: take the highest-scoring
# register, discard anything overlapping it, repeat.
#
# The collapse is deliberately WITHIN strand. A plus-strand and a minus-strand PQS
# at the same position are two different structures on two different templates,
# and merging them would destroy the very distinction this workflow measures.
#
# Inputs:   results/tables/pqs_catalog_raw.tsv.gz        (rule 12)
# Outputs:  results/tables/pqs_catalog.tsv.gz
#           results/tables/pqs_collapse_metrics.csv
#           cache/pqs_collapsed_n<raw>_ms<min_score>_v2.rds
#           results/figures/03_g4_calls/pqs_collapse_effect.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/03_g4_calls")
fig_root <- cfg$paths$figures %||% "results/figures"

raw_file <- tbl_path(cfg, "pqs_catalog_raw.tsv.gz")
if (!file.exists(raw_file))
  stop("rule-12 output missing — run `scan_pqs` first: ", raw_file)

min_score <- as.integer(cfg$pqsfinder$min_score %||% 47L)

message("[STEP 1] Reading raw PQS catalogue")
raw <- data.table::fread(raw_file, showProgress = FALSE)
message("  ", format(nrow(raw), big.mark = ","), " raw PQS")

if (!isTRUE(cfg$collapse$enabled %||% TRUE)) {
  message("collapse.enabled = false: writing the raw catalogue through unchanged.")
  data.table::fwrite(raw, tbl_path(cfg, "pqs_catalog.tsv.gz"), sep = "\t")
  write_metrics(metrics_table(
    list("collapse_enabled", FALSE, "overlapping registers were NOT collapsed"),
    list("n_pqs", nrow(raw), "PQS in the catalogue")),
    tbl_path(cfg, "pqs_collapse_metrics.csv"))
  quit(save = "no")
}

# The _v2 tag matches rule 12's: this table carries motif_sequence forward, and the
# row COUNT is unchanged by the strand-orientation fix, so a key without it would
# reuse a catalogue built under the old convention without any visible difference.
cache_file <- cache_path(cfg, sprintf("pqs_collapsed_n%d_ms%d_v2.rds", nrow(raw), min_score))

# --- 1. Collapse -----------------------------------------------------------
# Vectorised sweep rather than the per-region R loop in the sibling pipeline:
# order by strand, chromosome and descending score, then walk once keeping a hit
# only if it does not overlap an already-kept hit on the same chromosome+strand.
# data.table's foverlaps does the heavy lifting.
message("[STEP 2] Collapsing overlapping registers (score-first, within strand)")
collapsed <- cache_or_build(cache_file, {
  dt <- data.table::copy(raw)
  dt[, key_cs := paste(chr, motif_strand, sep = "|")]
  data.table::setorder(dt, key_cs, -motif_score, motif_start_genomic)
  keep <- logical(nrow(dt))
  # Walk each chromosome+strand block once. Within a block, maintain the set of
  # accepted intervals and reject anything overlapping one. Blocks are small
  # relative to the whole catalogue, so the quadratic term never bites.
  idx_by_block <- split(seq_len(nrow(dt)), dt$key_cs)
  nblk <- length(idx_by_block); done <- 0L
  report_every <- max(1L, nblk %/% 20L)
  for (bi in seq_len(nblk)) {
    idx <- idx_by_block[[bi]]
    s <- dt$motif_start_genomic[idx]; e <- dt$motif_end_genomic[idx]
    acc_s <- numeric(0); acc_e <- numeric(0)
    for (j in seq_along(idx)) {
      if (length(acc_s) && any(s[j] <= acc_e & e[j] >= acc_s)) next
      acc_s <- c(acc_s, s[j]); acc_e <- c(acc_e, e[j])
      keep[idx[j]] <- TRUE
    }
    done <- done + 1L
    if (done %% report_every == 0)
      message(sprintf("    %d / %d chromosome-strand blocks", done, nblk))
  }
  out <- dt[keep]
  out[, key_cs := NULL]
  data.table::setorder(out, chr, motif_start_genomic, motif_strand)
  out
})

n_raw <- nrow(raw); n_col <- nrow(collapsed)
message(sprintf("  %s -> %s PQS (%.2f%% removed as overlapping registers)",
                format(n_raw, big.mark = ","), format(n_col, big.mark = ","),
                100 * (1 - n_col / n_raw)))
if (n_col == 0) stop("Collapse removed every PQS; this cannot be right.")

# Re-id after collapsing so pqs_id is dense and stable in the published catalogue.
collapsed[, pqs_id := sprintf("pqs_%08d", seq_len(.N))]
data.table::fwrite(collapsed, tbl_path(cfg, "pqs_catalog.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "pqs_catalog.tsv.gz"))

# --- 2. Checks ------------------------------------------------------------
message("[STEP 3] Checks")
# No two kept PQS on the same chromosome and strand may overlap.
chk <- data.table::copy(collapsed)
data.table::setorder(chk, chr, motif_strand, motif_start_genomic)
chk[, prev_end := data.table::shift(motif_end_genomic), by = .(chr, motif_strand)]
n_overlap <- sum(chk$motif_start_genomic <= chk$prev_end, na.rm = TRUE)
if (n_overlap > 0)
  stop(sprintf(paste0(
    "%d collapsed PQS still overlap another on the same chromosome and strand, so ",
    "the collapse did not do its job and G4 counts per fragment will be inflated."),
    n_overlap))
message("  no residual same-strand overlaps")

pct_plus <- 100 * mean(collapsed$motif_strand == "+")
message(sprintf("  plus strand: %.2f%%", pct_plus))
invisible(warn_if_all_extreme(c(pct_plus), "collapsed PQS plus-strand percentage"))

# --- 3. Metrics ----------------------------------------------------------
per_region <- collapsed[, .N, by = scan_id]
metric_rows <- list(
  list("collapse_enabled", TRUE, "overlapping registers collapsed score-first within strand"),
  list("n_pqs_raw", n_raw, "PQS before collapsing"),
  list("n_pqs_collapsed", n_col, "PQS after collapsing; one call per physical quadruplex"),
  list("frac_removed_as_registers", signif(1 - n_col / n_raw, 6),
       "fraction removed as alternative registers of the same G4; without this, one quadruplex is counted many times"),
  list("n_pqs_plus", sum(collapsed$motif_strand == "+"), "collapsed PQS on the plus strand"),
  list("n_pqs_minus", sum(collapsed$motif_strand == "-"), "collapsed PQS on the minus strand"),
  list("pct_plus", signif(pct_plus, 6), "plus-strand percentage after collapsing"),
  list("n_regions_with_pqs", nrow(per_region), "scan regions with at least one collapsed PQS"),
  list("pqs_score_median", stats::median(collapsed$motif_score), "median score after collapsing"),
  list("residual_same_strand_overlaps", n_overlap,
       "must be 0; a non-zero value means the collapse failed")
)
write_metrics(do.call(metrics_table, metric_rows), tbl_path(cfg, "pqs_collapse_metrics.csv"))

# --- 4. Figure ----------------------------------------------------------
cmp <- data.frame(
  stage = factor(c("Raw registers", "Collapsed"), levels = c("Raw registers", "Collapsed")),
  n = c(n_raw, n_col))
p_c <- ggplot(cmp, aes(x = stage, y = n, fill = stage)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 3.6) +
  scale_fill_manual(values = c("grey70", "#1B9E77")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14)),
                     labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(title = sprintf("Collapsing alternative registers removes %.1f%% of calls",
                       100 * (1 - n_col / n_raw)),
       subtitle = "pqsfinder reports several loop assignments for one physical G4; keeping them all would count it repeatedly",
       x = NULL, y = "PQS") +
  theme_pub()
save_plot(p_c, "pqs_collapse_effect", "03_g4_calls", fig_root, width = 7, height = 5)

message("\n13_collapse_pqs.R done.")
