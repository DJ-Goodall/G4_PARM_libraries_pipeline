#!/usr/bin/env Rscript
# ============================================================================
# 24_topology_effects.R   (system R)   --- Stage F ---
#
# Does the FOLD matter, not just the presence of a motif? Parallel, antiparallel
# and hybrid G4s differ in loop geometry, groove accessibility and stability, so if
# a G4 acts on transcription through a physical mechanism, the topology is where
# that mechanism should show up.
#
# "MIXED" IS A LEVEL, NOT A GAP. G4ShapePredictor declines to call a topology when
# no class clears its precision threshold. Those PQS are plotted and modelled as
# their own stratum. They are NOT back-filled from pqsfinder loop lengths: in a
# sibling pipeline that substitution supplied ~85% of the "hybrid" and ~70% of the
# "antiparallel" stratum while agreeing with the classifier at kappa = -0.0098 —
# worse than chance — and the resulting topology-specific claims were about the
# heuristic, not about G4 structure.
#
# READ THIS ONLY IF THE CONTROL BENCHMARK PASSED. Rule 18b scores G4SP against
# literature G4s with structurally determined topology. Below the gate, the classes
# here are not demonstrably the classes structural work would assign, and this
# rule's tables are descriptive at best. The benchmark result is carried into this
# script's figure subtitle so it cannot be read without it.
#
# THE OVERLAP IS RECOMPUTED, AND CHECKED. Fragment-to-PQS links are rebuilt here
# with the same containment rule as rule 20, then asserted to reproduce rule 20's
# own n_g4 exactly. If the two ever disagree the assertion stops the run, rather
# than letting two slightly different definitions of "contains a G4" coexist in one
# results directory.
#
# Inputs:   results/tables/fragment_annotated.tsv.gz  (rule 20)
#           results/tables/pqs_catalog.tsv.gz         (rule 13)
#           results/tables/g4sp_topology.csv          (rule 16)
#           results/tables/g4sp_calibration_metrics.csv (rule 18c, for the caveat)
# Outputs:  results/tables/topology_effects_tests.csv
#           results/tables/fragment_topology.tsv.gz
#           results/figures/08_topology/{activity_by_topology,
#             topology_composition}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/08_topology")
fig_root <- cfg$paths$figures %||% "results/figures"

ann_file  <- tbl_path(cfg, "fragment_annotated.tsv.gz")
pqs_file  <- tbl_path(cfg, "pqs_catalog.tsv.gz")
topo_file <- tbl_path(cfg, "g4sp_topology.csv")
for (f in c(ann_file, pqs_file))
  if (!file.exists(f)) stop("Upstream output missing — run rules 13 and 20 first: ", f)

cells   <- cfg$cell_lines
min_cov <- as.numeric(cfg$annotation$min_coverage_fraction %||% 1.0)
st      <- cfg$statistics
min_per_group <- as.integer(st$min_fragments_per_group %||% 3L)
tl <- topology_levels(cfg)

message("[STEP 1] Reading")
ann <- data.table::fread(ann_file, showProgress = FALSE)
pqs <- data.table::fread(pqs_file, showProgress = FALSE)

topo <- if (file.exists(topo_file))
  data.table::as.data.table(readr::read_csv(topo_file, show_col_types = FALSE)) else
  data.table::data.table()
if (!nrow(topo) || !"g4sp_class" %in% names(topo) || all(is.na(topo$g4sp_class))) {
  warning(paste0(
    "No G4ShapePredictor calls are available (rule 16 produced nothing usable), so ",
    "the topology layer is absent. Empty tables are written; this is a missing ",
    "analysis, not a null result, and must not be reported as one."), call. = FALSE)
  readr::write_csv(data.frame(), tbl_path(cfg, "topology_effects_tests.csv"))
  data.table::fwrite(data.frame(), tbl_path(cfg, "fragment_topology.tsv.gz"), sep = "\t")
  quit(status = 0)
}
message(sprintf("  %s PQS, %s with a topology call",
                format(nrow(pqs), big.mark = ","),
                format(sum(!is.na(topo$g4sp_class)), big.mark = ",")))

# --- 1. Fragment -> PQS links, with the rule-20 consistency assertion -----
message("[STEP 2] Rebuilding fragment-PQS links")
fr <- unique(ann[, .(fragment_id, chr, start, end)])
fgr <- GenomicRanges::GRanges(fr$chr, IRanges::IRanges(fr$start + 1L, fr$end), strand = "*")
pgr <- GenomicRanges::GRanges(pqs$chr,
  IRanges::IRanges(pqs$motif_start_genomic, pqs$motif_end_genomic), strand = "*")

ov <- GenomicRanges::findOverlaps(fgr, pgr, ignore.strand = TRUE)
q <- S4Vectors::queryHits(ov); s <- S4Vectors::subjectHits(ov)
covf <- GenomicRanges::width(GenomicRanges::pintersect(fgr[q], pgr[s], ignore.strand = TRUE)) /
  GenomicRanges::width(pgr[s])
keep <- covf >= min_cov
q <- q[keep]; s <- s[keep]
links <- data.table::data.table(
  fragment_id = fr$fragment_id[q], pqs_id = pqs$pqs_id[s],
  motif_score = pqs$motif_score[s], motif_strand = pqs$motif_strand[s])
message("  ", format(nrow(links), big.mark = ","), " fragment-PQS links at coverage >= ",
        min_cov)

chk <- links[, .(n_g4_recomputed = .N), by = fragment_id]
cmp <- merge(unique(ann[, .(fragment_id, n_g4)]), chk, by = "fragment_id", all.x = TRUE)
cmp[is.na(n_g4_recomputed), n_g4_recomputed := 0L]
if (!all(cmp$n_g4 == cmp$n_g4_recomputed))
  stop(sprintf(paste0(
    "The fragment-PQS links rebuilt here disagree with rule 20's n_g4 for %d of %d ",
    "fragments. Two different definitions of 'contains a G4' would then coexist in ",
    "one results directory, and the topology strata would not be subsets of the G4 ",
    "strata. Check annotation.min_coverage_fraction and that both scripts read the ",
    "same pqs_catalog."),
    sum(cmp$n_g4 != cmp$n_g4_recomputed), nrow(cmp)))
message("  consistency with rule 20's n_g4: exact for all ",
        format(nrow(cmp), big.mark = ","), " fragments")

# --- 2. One topology per fragment -----------------------------------------
# The topology of the HIGHEST-SCORING contained motif. A fragment containing
# several motifs of different topology is a genuinely ambiguous unit, so
# n_topologies travels alongside and the ambiguous ones can be excluded.
message("[STEP 3] Per-fragment topology")
links <- merge(links, topo[, .(pqs_id, g4sp_class, g4sp_confidence)], by = "pqs_id",
               all.x = TRUE)
links <- links[!is.na(g4sp_class)]
data.table::setorder(links, fragment_id, -motif_score)
ftopo <- links[, .(topology = g4sp_class[1], top_motif_score = motif_score[1],
                   top_motif_strand = motif_strand[1],
                   n_topologies = length(unique(g4sp_class)),
                   n_pqs_with_topology = .N,
                   mean_confidence = mean(g4sp_confidence, na.rm = TRUE)),
                by = fragment_id]
data.table::fwrite(ftopo, tbl_path(cfg, "fragment_topology.tsv.gz"), sep = "\t")
message(sprintf("  %s fragments carry a topology; %.2f%% contain more than one class",
                format(nrow(ftopo), big.mark = ","),
                100 * mean(ftopo$n_topologies > 1)))
print(table(ftopo$topology, useNA = "ifany"))
invisible(warn_if_class_missing(factor(ftopo$topology, levels = tl), tl, "fragment topology"))

ann <- merge(ann, ftopo, by = "fragment_id", all.x = TRUE)
ann[is.na(topology) & n_g4 == 0, topology := "no_canonical_PQS"]
ann[, topology := factor(topology, levels = tl)]

# --- 3. Within-promoter activity by topology ------------------------------
message("[STEP 4] Within-promoter comparison by topology")
test_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

for (cl in cells) {
  acol <- paste0("activity_", cl)
  if (!acol %in% names(ann)) next
  d <- ann[is.finite(get(acol))]
  d[, centred := get(acol) - mean(get(acol), na.rm = TRUE), by = promoter_id]
  ref <- d[topology == "no_canonical_PQS", centred]
  if (!length(ref)) { message("  ", cl, ": no G4-free reference stratum"); next }
  for (tp in setdiff(tl, "no_canonical_PQS")) {
    x <- d[topology == tp, centred]
    if (length(x) < min_per_group) {
      message(sprintf("  %-6s %-16s only %d fragments; not tested", cl, tp, length(x)))
      next
    }
    w <- safe_test(stats::wilcox.test(x, ref), NULL)
    add_row(test = "topology_vs_no_pqs", cell_line = cl, topology = tp,
            n = length(x), n_reference = length(ref),
            effect_size = mean(x) - mean(ref),
            effect_label = "mean within-promoter activity difference vs fragments with no canonical PQS (log2)",
            cohens_d = cohens_d(x, ref),
            p_value = if (is.null(w)) NA_real_ else w$p.value)
    message(sprintf("  %-6s %-16s n = %-8s delta = %+.4f log2  d = %+.3f",
                    cl, tp, format(length(x), big.mark = ","),
                    mean(x) - mean(ref), cohens_d(x, ref)))
  }
  # Parallel vs antiparallel directly: the contrast the topology hypothesis is
  # actually about, and it does not depend on the G4-free reference at all.
  a <- d[topology == "parallel", centred]; b <- d[topology == "antiparallel", centred]
  if (length(a) >= min_per_group && length(b) >= min_per_group) {
    w <- safe_test(stats::wilcox.test(a, b), NULL)
    add_row(test = "parallel_vs_antiparallel", cell_line = cl, topology = "parallel-antiparallel",
            n = length(a), n_reference = length(b),
            effect_size = mean(a) - mean(b),
            effect_label = "mean within-promoter activity, parallel minus antiparallel (log2)",
            cohens_d = cohens_d(a, b),
            p_value = if (is.null(w)) NA_real_ else w$p.value)
  }
}

tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "topology_effects_tests.csv"))

# --- 4. The caveat, carried from rule 18c ---------------------------------
calib_f <- tbl_path(cfg, "g4sp_calibration_metrics.csv")
caveat <- "Control benchmark not available — run rules 18b and 18c before interpreting these strata"
if (file.exists(calib_f)) {
  cm <- readr::read_csv(calib_f, show_col_types = FALSE)
  gp <- cm$value[cm$metric == "gate_passed"]
  nc <- cm$value[cm$metric == "n_controls_correct"]
  nt <- cm$value[cm$metric == "n_controls"]
  caveat <- if (length(gp) && identical(tolower(gp[1]), "true"))
    sprintf("G4SP passed its control benchmark (%s/%s literature G4s)", nc[1], nt[1]) else
    sprintf("G4SP FAILED its control benchmark (%s/%s) — these strata are exploratory", nc[1], nt[1])
}
message("  caveat carried into the figures: ", caveat)

# --- 5. Figures ------------------------------------------------------------
message("[STEP 5] Figures")
set.seed(2026)
sm <- ann[!is.na(topology)]
sm <- sm[sample(.N, min(.N, 4e5))]
long <- data.table::melt(sm, id.vars = "topology",
                         measure.vars = intersect(paste0("activity_", cells), names(sm)),
                         variable.name = "cell_line", value.name = "activity")
long$cell_line <- factor(sub("^activity_", "", as.character(long$cell_line)), levels = cells)
long <- long[is.finite(activity)]

if (nrow(long)) {
  p_t <- ggplot(long, aes(x = topology, y = activity, fill = topology)) +
    geom_boxplot(outlier.shape = NA) +
    facet_wrap(~cell_line) +
    scale_fill_manual(values = topology_palette(cfg), guide = "none", drop = FALSE) +
    scale_x_discrete(labels = topology_labels(cfg), drop = FALSE) +
    coord_cartesian(ylim = stats::quantile(long$activity, c(0.01, 0.99), na.rm = TRUE)) +
    labs(title = "Fragment activity by predicted G4 topology",
         subtitle = paste0(caveat,
                           ". Unadjusted view; the within-promoter contrasts are in ",
                           "topology_effects_tests.csv. 'Mixed / unresolved' is G4SP ",
                           "declining to call and is never back-filled"),
         x = NULL, y = "log2 activity") +
    theme_pub() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
  save_plot(p_t, "activity_by_topology", "08_topology", fig_root, width = 12, height = 5.5)
}

comp <- as.data.frame(table(topology = ftopo$topology))
comp$topology <- factor(comp$topology, levels = tl)
p_c <- ggplot(comp, aes(x = topology, y = Freq, fill = topology)) +
  geom_col() +
  geom_text(aes(label = format(Freq, big.mark = ",")), vjust = -0.35, size = 3.2) +
  scale_fill_manual(values = topology_palette(cfg), guide = "none", drop = FALSE) +
  scale_x_discrete(labels = topology_labels(cfg), drop = FALSE) +
  labs(title = "Topology composition of G4-containing fragments",
       subtitle = sprintf("%s fragments with a call at g4sp.precision = %s. %s",
                          format(nrow(ftopo), big.mark = ","),
                          as.character(cfg$g4sp$precision), caveat),
       x = NULL, y = "Fragments") +
  theme_pub() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p_c, "topology_composition", "08_topology", fig_root, width = 9, height = 5)

message("\n24_topology_effects.R done.")
