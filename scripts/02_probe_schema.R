#!/usr/bin/env Rscript
# ============================================================================
# 02_probe_schema.R   (system R)   --- Stage A ---
#
# Read the header and a leading chunk of the MH4 count table and write down what
# is actually in it. This rule runs first and is deliberately cheap, because the
# deposit's exact column names are documented nowhere: GEO says only "See
# methods / count tables and normalized (log2RPM) data". Everything downstream
# discovers columns through discover_replicates() rather than hard-coding them,
# and this is where a mismatch is caught.
#
# It also counts the substrate for the cloned-orientation test (Stage G): genomic
# intervals present in the library on BOTH strands. Because the `strand` column
# is the orientation the fragment was cloned in, such a pair measures the same
# sequence with its G4 on the template strand in one copy and the non-template
# strand in the other, holding promoter, GC, length and abundance exactly
# constant. If there are too few pairs the test is dropped explicitly rather than
# reported weakly.
#
# Inputs:   config counts.file
# Outputs:  results/tables/schema.tsv
#           results/tables/schema_metrics.csv
#           cache/counts_head.rds        (first chunk, for the fixture tests)
#           results/figures/01_qc/{fragment_length_distribution,
#             count_column_totals}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/01_qc")
fig_root <- cfg$paths$figures %||% "results/figures"

counts_file <- cfg$counts$file
if (!file.exists(counts_file))
  stop("Count table not found: ", counts_file,
       "\nFetch it first: scripts/01_download_data.sh",
       "\n(or point config/config.local.yaml at an existing copy)")

# --- 1. Header --------------------------------------------------------------
message("[STEP 1] Reading header of ", basename(counts_file))
header <- names(data.table::fread(counts_file, nrows = 0L))
message("  ", length(header), " columns")

# --- 2. Classify every column ----------------------------------------------
# Fixed columns, then the input columns, then everything matching <name>_B<n>.
# The `_B[0-9]+$` anchor is what keeps "K562_B1" in and "K562_HeatShock_B1" out:
# the perturbation arms are in this file but out of scope for this workflow.
message("[STEP 2] Classifying columns")
coord_cols <- intersect(c("chr", "start", "end", "strand"), header)
ipcr_col   <- cfg$counts$ipcr_column %||% "iPCR"
pdna_cols  <- intersect(cfg$counts$pdna_columns %||% character(0), header)
pdna_sum   <- cfg$counts$pdna_sum_column %||% "pDNA_T1_T2_sum"
rep_pat    <- cfg$counts$replicate_pattern %||% "^%s_B[0-9]+$"

all_rep_like <- grep("_B[0-9]+$", header, value = TRUE)
# Sample name = the column minus the _B<n> suffix.
all_samples <- unique(sub("_B[0-9]+$", "", all_rep_like))

classify <- function(col) {
  if (col %in% coord_cols) return("coordinate")
  if (identical(col, ipcr_col)) return("input_ipcr")
  if (col %in% pdna_cols) return("input_pdna")
  if (identical(col, pdna_sum)) return("input_pdna_sum")
  if (grepl("^pDNA", col)) return("input_pdna_other")
  if (col %in% all_rep_like) {
    smp <- sub("_B[0-9]+$", "", col)
    if (smp %in% cfg$cell_lines) return("cdna_in_scope") else return("cdna_out_of_scope")
  }
  "unclassified"
}
schema <- data.frame(
  column = header,
  class  = vapply(header, classify, character(1), USE.NAMES = FALSE),
  sample = ifelse(header %in% all_rep_like, sub("_B[0-9]+$", "", header), NA_character_),
  stringsAsFactors = FALSE)

# Hard gate: a configured cell line with no replicate columns is a structurally
# impossible state, not a weak result. discover_replicates(strict = TRUE) stops
# with the pattern and the full column list in the message.
reps <- discover_replicates(header, cfg, strict = TRUE)
for (cl in names(reps))
  message(sprintf("  %-8s -> %s", cl, paste(reps[[cl]], collapse = ", ")))
out_of_scope <- setdiff(all_samples, cfg$cell_lines)
if (length(out_of_scope))
  message("  out of scope (present but unread): ", paste(out_of_scope, collapse = ", "))

for (needed in c(ipcr_col, pdna_sum)) {
  if (!needed %in% header)
    stop("Required input column '", needed, "' is not in the count table.\n",
         "Columns present: ", paste(header, collapse = ", "))
}

readr::write_tsv(schema, tbl_path(cfg, "schema.tsv"))
message("  wrote ", tbl_path(cfg, "schema.tsv"))

# --- 3. Read the table ------------------------------------------------------
# Only the columns this workflow uses. The file is ~190 MB gzipped and millions
# of rows, so the selection matters.
keep <- c(coord_cols, ipcr_col, pdna_cols, pdna_sum, unlist(reps, use.names = FALSE))
message("[STEP 3] Reading ", length(keep), " of ", length(header), " columns")
dt <- data.table::fread(counts_file, select = keep, showProgress = FALSE)
message("  ", format(nrow(dt), big.mark = ","), " fragments")
if (!nrow(dt)) stop("The count table has no rows.")

# --- 4. Structural checks --------------------------------------------------
# The precomputed sum column should equal T1 + T2. This is cheap and it is the
# check that catches "we are reading the wrong columns" before any normalisation
# depends on them.
message("[STEP 4] Structural checks")
sum_ok_frac <- NA_real_
if (length(pdna_cols) >= 2) {
  lhs <- rowSums(as.matrix(dt[, ..pdna_cols]), na.rm = TRUE)
  rhs <- as.numeric(dt[[pdna_sum]])
  agree <- abs(lhs - rhs) < 1e-6
  sum_ok_frac <- mean(agree, na.rm = TRUE)
  message(sprintf("  %s == %s: %.4f%% of rows",
                  paste(pdna_cols, collapse = " + "), pdna_sum, 100 * sum_ok_frac))
  if (sum_ok_frac < 0.999)
    warning(sprintf(paste0(
      "%s does not equal the sum of %s in %.2f%% of rows. Either the deposit's ",
      "sum column means something other than T1+T2, or the wrong columns are ",
      "configured as counts.pdna_columns. Resolve this before trusting any ",
      "normalisation: results/tables/schema.tsv lists what was found."),
      pdna_sum, paste(pdna_cols, collapse = "+"), 100 * (1 - sum_ok_frac)),
      call. = FALSE)
}

# Fragment length. The source study describes MPRA fragment lengths as 88-600 bp
# (that is the range PARM's 600 bp input matrix was built for), but the deposited
# library reaches further. Fragments outside the stated range are NOT dropped
# here -- they are real measurements and this workflow has no 600 bp input
# constraint -- but the fraction is recorded, because it is a difference between
# what we analyse and what the model was trained on.
dt[, fragment_length := end - start]
len_q <- stats::quantile(dt$fragment_length, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
message(sprintf("  fragment length: min %d, median %d, max %d bp",
                len_q[[1]], len_q[[3]], len_q[[5]]))
frac_outside <- mean(dt$fragment_length < 88 | dt$fragment_length > 600, na.rm = TRUE)
message(sprintf("  outside the study's stated 88-600 bp range: %.3f%%", 100 * frac_outside))
if (len_q[[1]] < 50)
  warning(sprintf(paste0(
    "The shortest fragment is %d bp. Below ~50 bp, check that start/end are the ",
    "BED half-open coordinates they appear to be rather than something else."),
    len_q[[1]]), call. = FALSE)

# --- 5. Input-column distributions -----------------------------------------
# This is the evidence that settles the normalisation denominator. iPCR counts
# are single digits, so the source study's stated ">= 10" exclusion cannot be an
# iPCR filter; the same threshold on pDNA_T1_T2_sum retains most of the library.
# See docs/decisions/normalization-denominator.md.
message("[STEP 5] Input-column distributions")
input_summary <- dplyr::bind_rows(lapply(c(ipcr_col, pdna_cols, pdna_sum), function(cl) {
  v <- as.numeric(dt[[cl]])
  data.frame(column = cl,
             total = sum(v, na.rm = TRUE),
             median = stats::median(v, na.rm = TRUE),
             q25 = stats::quantile(v, 0.25, na.rm = TRUE, names = FALSE),
             q75 = stats::quantile(v, 0.75, na.rm = TRUE, names = FALSE),
             max = max(v, na.rm = TRUE),
             frac_zero = mean(v == 0, na.rm = TRUE),
             frac_ge_10 = mean(v >= 10, na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
print(input_summary)

norm_col  <- cfg$normalization$column
norm_thr  <- cfg$normalization$threshold %||% 10
frac_kept <- mean(as.numeric(dt[[norm_col]]) >= norm_thr, na.rm = TRUE)
message(sprintf("  filter %s >= %s retains %.2f%% of fragments",
                norm_col, norm_thr, 100 * frac_kept))
if (frac_kept < 0.20)
  warning(sprintf(paste0(
    "The configured filter %s >= %s retains only %.2f%% of fragments. On the ",
    "iPCR column that is expected (counts are single digits) and is exactly why ",
    "normalization.column defaults to the pDNA sum -- but if you meant to ",
    "normalise to pDNA, this says the wrong column is configured."),
    norm_col, norm_thr, 100 * frac_kept), call. = FALSE)

# --- 6. Cloned-orientation pairs -------------------------------------------
# The Stage-G substrate. Counted here so the decision to run or drop rule 27 is
# made on a number rather than an assumption.
message("[STEP 6] Cloned-orientation pairs")
n_both <- 0L
if ("strand" %in% names(dt)) {
  strand_tab <- table(dt$strand)
  message("  strand column: ", paste(sprintf("%s = %s", names(strand_tab),
                                             format(as.integer(strand_tab), big.mark = ",")),
                                     collapse = ", "))
  iv <- dt[, .(n_strands = length(unique(strand))), by = .(chr, start, end)]
  n_both <- sum(iv$n_strands > 1L)
  message(sprintf("  intervals present on BOTH strands: %s of %s (%.3f%%)",
                  format(n_both, big.mark = ","),
                  format(nrow(iv), big.mark = ","), 100 * n_both / nrow(iv)))
  min_pairs <- cfg$orientation$min_pairs %||% 200
  if (n_both < min_pairs)
    warning(sprintf(paste0(
      "Only %d intervals appear on both strands (rule 27 needs at least %d). The ",
      "cloned-orientation test should be DROPPED and said to be dropped in the ",
      "README, not run on this many pairs."), n_both, min_pairs), call. = FALSE)
} else {
  warning("No `strand` column: the cloned-orientation test (rule 27) cannot run.",
          call. = FALSE)
}

# --- 7. Cache the leading chunk --------------------------------------------
# A small, real slice for the fixture-based tests in verify/. Keeping real rows
# rather than synthetic ones means the normalisation test exercises the actual
# column semantics.
head_n <- min(1000L, nrow(dt))
saveRDS(as.data.frame(dt[seq_len(head_n)]), cache_path(cfg, "counts_head.rds"))
message("  cached first ", head_n, " rows to ", cache_path(cfg, "counts_head.rds"))

# --- 8. Metrics -------------------------------------------------------------
metrics <- metrics_table(
  list("n_columns_total", length(header),
       "columns in the deposited count table"),
  list("n_fragments", nrow(dt),
       "rows in the count table, i.e. distinct library fragments"),
  list("cell_lines_in_scope", paste(cfg$cell_lines, collapse = ","),
       "configured cell lines, all with replicate columns present"),
  list("n_replicates_per_cell", paste(sprintf("%s=%d", names(reps), lengths(reps)),
                                      collapse = ","),
       "replicate columns discovered per cell line"),
  list("samples_out_of_scope", paste(out_of_scope, collapse = ","),
       "sample columns present in the file but deliberately unread (other cell lines and the treatment arms)"),
  list("pdna_sum_agrees_frac", signif(sum_ok_frac, 6),
       "fraction of rows where the precomputed pDNA sum equals T1 + T2; a structural check that the right columns are configured"),
  list("fragment_length_min", len_q[[1]], "shortest fragment (bp)"),
  list("fragment_length_median", len_q[[3]], "median fragment length (bp)"),
  list("fragment_length_max", len_q[[5]], "longest fragment (bp)"),
  list("frac_outside_88_600bp", signif(frac_outside, 6),
       "fraction of fragments outside the 88-600 bp range the source study states; kept, not dropped, but the models PARM was trained on did not see them"),
  list("norm_column", norm_col, "column used as the normalisation denominator"),
  list("norm_threshold", norm_thr, "minimum count in the normalisation column"),
  list("frac_fragments_pass_filter", signif(frac_kept, 6),
       "fraction of fragments retained by the normalisation filter"),
  list("ipcr_median_SUPPL", input_summary$median[input_summary$column == ipcr_col],
       "median iPCR count; single digits here, which is why >= 10 cannot be an iPCR filter"),
  list("pdna_sum_median_SUPPL", input_summary$median[input_summary$column == pdna_sum],
       "median pDNA sum count, for comparison with the iPCR median"),
  list("n_both_orientations", n_both,
       "genomic intervals present in the library on both strands; the substrate for rule 27")
)
write_metrics(metrics, tbl_path(cfg, "schema_metrics.csv"))
readr::write_csv(input_summary, tbl_path(cfg, "input_column_summary.csv"))

# --- 9. Figures -------------------------------------------------------------
message("[STEP 9] Figures")
p_len <- ggplot(dt[sample(.N, min(.N, 2e5))], aes(x = fragment_length)) +
  geom_histogram(bins = 80, fill = "grey35", colour = NA) +
  labs(title = sprintf("MH4 fragment lengths (median %d bp, range %d-%d)",
                       len_q[[3]], len_q[[1]], len_q[[5]]),
       subtitle = "The source study reports 88-600 bp",
       x = "Fragment length (bp)", y = "Fragments") +
  theme_pub()
save_plot(p_len, "fragment_length_distribution", "01_qc", fig_root, width = 8, height = 5)

p_tot <- ggplot(input_summary, aes(x = reorder(column, total), y = total)) +
  geom_col(fill = "grey35") +
  coord_flip() +
  scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(title = "Input-column totals",
       subtitle = sprintf("median counts: %s = %s, %s = %s",
                          ipcr_col, input_summary$median[input_summary$column == ipcr_col],
                          pdna_sum, input_summary$median[input_summary$column == pdna_sum]),
       x = NULL, y = "Total counts") +
  theme_pub()
save_plot(p_tot, "count_column_totals", "01_qc", fig_root, width = 8, height = 5)

message("\n02_probe_schema.R done.")
