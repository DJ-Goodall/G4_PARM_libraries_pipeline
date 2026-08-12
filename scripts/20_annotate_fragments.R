#!/usr/bin/env Rscript
# ============================================================================
# 20_annotate_fragments.R   (system R)   --- Stage E ---
#
# Join the G4 calls to the fragments and build the analysis table every statistic
# in Stage F reads.
#
# TWO STRAND FRAMES, AND WHY BOTH ARE NEEDED. A G4 is "on the template strand"
# relative to a direction of transcription, so the classification depends on which
# direction you mean:
#
#   vs REPORTER  transcription in the assay runs along the fragment's CLONED
#                orientation. This is the frame the measured activity can actually
#                respond to: if a G4 impedes polymerase or is displaced by it, it
#                does so in the reporter, not in the genome. Primary.
#
#   vs PROMOTER  transcription in the fragment's native genomic context runs along
#                the promoter's strand. This is the frame that speaks to the
#                endogenous locus. Secondary.
#
# The plan for this workflow specified the promoter frame only. That is incomplete:
# the library clones fragments in both orientations (~50/50), so for half of the
# assignments the two frames DISAGREE, and an analysis in the promoter frame alone
# averages the causal effect with its own mirror image and dilutes it toward zero.
# Both are computed; `g4_class` is the reporter frame and `g4_class_promoter` the
# promoter frame, and rule 22 reports them side by side.
#
# In both frames: a G4 whose G-runs lie on the same strand as the direction of
# transcription is on the NON-TEMPLATE (coding) strand -- the polymerase reads the
# other strand and the G-rich strand is displaced, where it is free to fold. A G4
# on the opposite strand is on the TEMPLATE strand, in the polymerase's path.
#
# OVERLAP IS STRAND-AGNOSTIC, STRAND IS DATA. findOverlaps() is called with
# ignore.strand = TRUE throughout and the G4's strand travels as a column. Passing
# stranded ranges to a strand-aware findOverlaps() is what made a sibling
# pipeline's strand table read 100% in every row with p = 4.7e-243: the comparison
# was true by construction. A degenerate-table detector guards that here.
#
# CONTAINMENT, NOT MERE OVERLAP. A G4 needs all four G-runs to fold, so a motif cut
# in half by a fragment boundary cannot form in that fragment. The default
# requires the motif to be fully inside the fragment
# (annotation.min_coverage_fraction = 1.0); lower it only deliberately.
#
# Inputs:   cache/fragment_promoter_map.rds            (rule 05)
#           results/tables/pqs_catalog.tsv.gz          (rule 13)
#           results/tables/fragment_g4hunter.tsv.gz    (rule 14)
#           cache/scan_regions.rds, cache/scan_seqs.rds (rule 10, for GC)
# Outputs:  results/tables/fragment_annotated.tsv.gz
#           results/tables/fragment_annotation_metrics.csv
#           cache/fragment_annotated_n<pairs>_ms<min_score>.rds
#           results/figures/06_fragment_effects/{g4_class_counts,
#             gc_by_g4_class,fragment_length_by_g4_class}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges); library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("cache", "results/tables", "results/figures/06_fragment_effects")
fig_root <- cfg$paths$figures %||% "results/figures"

map_file <- cache_path(cfg, "fragment_promoter_map.rds")
pqs_file <- tbl_path(cfg, "pqs_catalog.tsv.gz")
gh_file  <- tbl_path(cfg, "fragment_g4hunter.tsv.gz")
for (f in c(map_file, pqs_file))
  if (!file.exists(f)) stop("Upstream output missing — run rules 05 and 13 first: ", f)

min_cov   <- as.numeric(cfg$annotation$min_coverage_fraction %||% 1.0)
min_score <- as.integer(cfg$pqsfinder$min_score %||% 47L)
cells     <- cfg$cell_lines
lv        <- g4_class_levels(cfg)

pmap <- readRDS(map_file)
pqs  <- data.table::fread(pqs_file, showProgress = FALSE)
message("[STEP 1] ", format(nrow(pmap), big.mark = ","), " fragment-promoter pairs, ",
        format(nrow(pqs), big.mark = ","), " PQS")

cache_file <- cache_path(cfg, sprintf("fragment_annotated_n%d_ms%d.rds",
                                      nrow(pmap), min_score))

# --- 1. Fragment x PQS overlap --------------------------------------------
message("[STEP 2] Overlapping fragments with PQS (ignore.strand = TRUE)")
ann <- cache_or_build(cache_file, {
  dt <- data.table::copy(pmap)
  dt[, pair_id := seq_len(.N)]

  frag_gr <- GenomicRanges::GRanges(dt$chr,
    IRanges::IRanges(dt$start + 1L, dt$end), strand = "*")
  pqs_gr <- GenomicRanges::GRanges(pqs$chr,
    IRanges::IRanges(pqs$motif_start_genomic, pqs$motif_end_genomic), strand = "*")

  ov <- GenomicRanges::findOverlaps(frag_gr, pqs_gr, ignore.strand = TRUE)
  q <- S4Vectors::queryHits(ov); s <- S4Vectors::subjectHits(ov)
  message("  ", format(length(ov), big.mark = ","), " raw fragment-PQS overlaps")

  # Coverage fraction: how much of the MOTIF lies inside the fragment.
  covw <- GenomicRanges::width(GenomicRanges::pintersect(
    frag_gr[q], pqs_gr[s], ignore.strand = TRUE))
  covf <- covw / GenomicRanges::width(pqs_gr[s])
  keep <- covf >= min_cov
  message(sprintf("  %s kept at coverage_fraction >= %.2f (%.2f%% of overlaps; the rest are motifs cut by a fragment boundary and cannot fold)",
                  format(sum(keep), big.mark = ","), min_cov, 100 * mean(keep)))
  q <- q[keep]; s <- s[keep]; covf <- covf[keep]

  hits <- data.table::data.table(
    pair_id = q,
    motif_strand = pqs$motif_strand[s],
    motif_score = pqs$motif_score[s],
    coverage_fraction = covf,
    promoter_strand = dt$promoter_strand[q],
    cloned_strand = dt$cloned_strand[q])

  # The two strand frames. See the header for why both exist.
  hits[, on_template_vs_reporter := motif_strand != cloned_strand]
  hits[, on_template_vs_promoter := motif_strand != promoter_strand]

  agg <- hits[, .(
    n_g4 = .N,
    max_pqs_score = max(motif_score),
    max_coverage_fraction = max(coverage_fraction),
    n_g4_template_reporter = sum(on_template_vs_reporter),
    n_g4_nontemplate_reporter = sum(!on_template_vs_reporter),
    n_g4_template_promoter = sum(on_template_vs_promoter),
    n_g4_nontemplate_promoter = sum(!on_template_vs_promoter)
  ), by = pair_id]

  dt <- merge(dt, agg, by = "pair_id", all.x = TRUE)
  for (cc in c("n_g4", "n_g4_template_reporter", "n_g4_nontemplate_reporter",
               "n_g4_template_promoter", "n_g4_nontemplate_promoter"))
    dt[is.na(get(cc)), (cc) := 0L]
  dt[, overlaps_g4 := n_g4 > 0]
  dt
})

# --- 2. The strand classes ------------------------------------------------
message("[STEP 3] Strand classification")
mk_class <- function(t, nt) {
  factor(data.table::fcase(
    t == 0 & nt == 0, "none",
    t > 0 & nt == 0,  "template",
    t == 0 & nt > 0,  "nontemplate",
    default = "both"), levels = lv)
}
ann[, g4_class := mk_class(n_g4_template_reporter, n_g4_nontemplate_reporter)]
ann[, g4_class_promoter := mk_class(n_g4_template_promoter, n_g4_nontemplate_promoter)]

print(table(ann$g4_class, useNA = "ifany"))
invisible(warn_if_class_missing(ann$g4_class, lv, "g4_class (reporter frame)"))

# The anti-tautology gate. If the two frames were identical in every row, the
# cloned orientation would not be varying and one of the two classifications would
# be a relabelling of the other rather than an independent view.
agree <- mean(as.character(ann$g4_class) == as.character(ann$g4_class_promoter))
message(sprintf("  the reporter and promoter frames agree in %.2f%% of pairs", 100 * agree))
if (agree > 0.99)
  warning(sprintf(paste0(
    "The reporter-frame and promoter-frame G4 classes agree in %.2f%% of pairs. ",
    "They should differ for roughly half, because the library clones fragments in ",
    "both orientations. Agreement this complete means cloned_strand and ",
    "promoter_strand are not varying independently -- check that cloned_strand is ",
    "the fragment's own strand column and not a copy of the promoter's."),
    100 * agree), call. = FALSE)

# Fragments whose G4s sit on both strands are a mixed class and are kept visible
# rather than folded into either arm.
pct_by_class <- 100 * prop.table(table(ann$g4_class))
invisible(warn_if_all_extreme(as.numeric(pct_by_class[c("template", "nontemplate")]),
                    "template/non-template percentage"))

# --- 3. GC content, per distinct fragment --------------------------------
# GC is the single most important covariate: G4-forming sequence is GC-rich and GC
# independently predicts promoter activity, so an unadjusted G4 effect is partly a
# GC effect. Computed once per distinct fragment from the cached region sequences.
message("[STEP 4] GC content")
reg_file <- cache_path(cfg, "scan_regions.rds")
seq_file <- cache_path(cfg, "scan_seqs.rds")
if (file.exists(reg_file) && file.exists(seq_file)) {
  scan_gr <- readRDS(reg_file); scan_seqs <- readRDS(seq_file)
  fr <- unique(ann[, .(fragment_id, chr, start, end)])
  fgr <- GenomicRanges::GRanges(fr$chr, IRanges::IRanges(fr$start + 1L, fr$end),
                                strand = "*")
  hit <- GenomicRanges::findOverlaps(fgr, scan_gr, type = "within", select = "first",
                                    ignore.strand = TRUE)
  fr[, gc_content := NA_real_]
  ok <- !is.na(hit)
  sub_seqs <- Biostrings::subseq(
    scan_seqs[hit[ok]],
    start = fr$start[ok] + 1L - GenomicRanges::start(scan_gr)[hit[ok]] + 1L,
    width = fr$end[ok] - fr$start[ok])
  fr[ok, gc_content := gc_fraction(sub_seqs)]
  ann <- merge(ann, fr[, .(fragment_id, gc_content)], by = "fragment_id", all.x = TRUE)
  message(sprintf("  median GC %.4f; %.2f%% of fragments scored",
                  stats::median(ann$gc_content, na.rm = TRUE),
                  100 * mean(!is.na(ann$gc_content))))
} else {
  ann[, gc_content := NA_real_]
  warning("Scan-region sequences missing: gc_content is NA and every model that ",
          "adjusts for GC will silently drop it. Run rule 10.", call. = FALSE)
}

# --- 4. G4Hunter --------------------------------------------------------
if (file.exists(gh_file)) {
  g4h <- data.table::fread(gh_file, select = c("fragment_id", "g4h_max", "g4h_mean",
                                               "g4h_positive", "g4h_strand"),
                           showProgress = FALSE)
  ann <- merge(ann, g4h, by = "fragment_id", all.x = TRUE)
  message(sprintf("[STEP 5] G4Hunter joined; %.2f%% of pairs have a score",
                  100 * mean(!is.na(ann$g4h_max))))
} else {
  message("[STEP 5] G4Hunter table not present; skipping (run rule 14)")
}

# --- 5. Write ----------------------------------------------------------
message("[STEP 6] Writing")
ann[, pair_id := NULL]
data.table::fwrite(ann, tbl_path(cfg, "fragment_annotated.tsv.gz"), sep = "\t")
message("  wrote ", tbl_path(cfg, "fragment_annotated.tsv.gz"),
        " (", format(nrow(ann), big.mark = ","), " pairs)")

# --- 6. Metrics -------------------------------------------------------
cls_tab <- table(ann$g4_class)
metric_rows <- list(
  list("n_pairs", nrow(ann), "fragment-promoter pairs, the unit of analysis"),
  list("min_coverage_fraction", min_cov,
       "fraction of a motif that must lie inside a fragment to count; 1.0 = fully contained, because a G4 cut by a fragment boundary cannot fold"),
  list("frac_pairs_with_g4", signif(mean(ann$overlaps_g4), 6),
       "fraction of pairs whose fragment fully contains at least one PQS"),
  list("primary_strand_frame", "reporter",
       "g4_class is relative to the fragment's CLONED orientation, the direction transcription actually runs in the assay; g4_class_promoter is the native-locus frame"),
  list("frame_agreement", signif(agree, 6),
       "fraction of pairs where the reporter and promoter frames give the same class; expected near 0.5 because the library is cloned in both orientations")
)
for (k in lv) metric_rows <- c(metric_rows, list(
  list(sprintf("n_%s", k), as.integer(cls_tab[[k]] %||% 0L),
       sprintf("pairs in g4_class '%s' (reporter frame)", k))))
metric_rows <- c(metric_rows, list(
  list("median_gc_g4_none", signif(stats::median(
    ann$gc_content[ann$g4_class == "none"], na.rm = TRUE), 6),
    "median GC of fragments with no contained G4"),
  list("median_gc_g4_any", signif(stats::median(
    ann$gc_content[ann$g4_class != "none"], na.rm = TRUE), 6),
    "median GC of fragments containing a G4. The gap between these two is the confounder every model in Stage F must adjust for"),
  list("median_length_g4_none", stats::median(
    ann$fragment_length[ann$g4_class == "none"], na.rm = TRUE),
    "median length of fragments with no contained G4"),
  list("median_length_g4_any", stats::median(
    ann$fragment_length[ann$g4_class != "none"], na.rm = TRUE),
    "median length of fragments containing a G4; longer by detection probability alone, hence the length covariate and the length-matched arm")))
write_metrics(do.call(metrics_table, metric_rows),
              tbl_path(cfg, "fragment_annotation_metrics.csv"))

# --- 7. Figures ------------------------------------------------------
message("[STEP 7] Figures")
pal <- g4_class_palette(cfg); labs_ <- g4_class_labels(cfg)

cd <- as.data.frame(cls_tab); names(cd) <- c("g4_class", "n")
cd$g4_class <- factor(as.character(cd$g4_class), levels = lv)
p_cc <- ggplot(cd, aes(x = g4_class, y = n, fill = g4_class)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = pal) +
  scale_x_discrete(labels = labs_, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.13)),
                     labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(title = "Fragment-promoter pairs by G4 strand class (reporter frame)",
       subtitle = sprintf("Motifs must be fully contained in the fragment. The reporter and promoter frames agree in %.1f%% of pairs",
                          100 * agree),
       x = NULL, y = "Pairs") +
  theme_pub()
save_plot(p_cc, "g4_class_counts", "06_fragment_effects", fig_root, width = 8, height = 5)

if (any(!is.na(ann$gc_content))) {
  set.seed(2026)
  sm <- ann[sample(.N, min(.N, 3e5))]
  p_gc <- ggplot(sm[!is.na(gc_content)], aes(x = g4_class, y = gc_content, fill = g4_class)) +
    geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
    scale_fill_manual(values = pal) +
    scale_x_discrete(labels = labs_, drop = FALSE) +
    labs(title = "GC content by G4 strand class",
         subtitle = sprintf("median %.3f with a G4 vs %.3f without — the confounder every Stage F model adjusts for, and the reason for the GC-matched arm",
                            stats::median(ann$gc_content[ann$g4_class != "none"], na.rm = TRUE),
                            stats::median(ann$gc_content[ann$g4_class == "none"], na.rm = TRUE)),
         x = NULL, y = "GC fraction") +
    theme_pub()
  save_plot(p_gc, "gc_by_g4_class", "06_fragment_effects", fig_root, width = 8, height = 5)

  p_fl <- ggplot(sm, aes(x = g4_class, y = fragment_length, fill = g4_class)) +
    geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
    scale_fill_manual(values = pal) +
    scale_x_discrete(labels = labs_, drop = FALSE) +
    coord_cartesian(ylim = stats::quantile(ann$fragment_length, c(0.01, 0.99))) +
    labs(title = "Fragment length by G4 strand class",
         subtitle = "Longer fragments contain a G4 more often by detection probability alone; hence the length covariate and the length-matched sensitivity arm",
         x = NULL, y = "Fragment length (bp)") +
    theme_pub()
  save_plot(p_fl, "fragment_length_by_g4_class", "06_fragment_effects", fig_root,
            width = 8, height = 5)
}

message("\n20_annotate_fragments.R done.")
