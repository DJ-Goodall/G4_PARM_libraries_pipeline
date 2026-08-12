#!/usr/bin/env Rscript
# ============================================================================
# 26_cross_cell_replication.R   (system R)   --- Stage F ---
#
# The strongest control this design has. There is no treatment contrast in scope,
# so nothing else can distinguish a real effect from a systematic artefact of the
# library, the normalisation or the G4 calls. But an artefact of any of those is
# SHARED across cell lines, because all three read the same fragments from the same
# plasmid pool through the same pipeline — while a real regulatory effect is
# measured three times independently.
#
# That cuts both ways, and the direction matters for how the result is read:
#   * a G4 effect that replicates across HepG2, K562 and U2OS is either real or a
#     shared artefact — replication alone cannot separate those, which is why the
#     permutation nulls in rule 28 exist alongside this;
#   * a G4 effect that does NOT replicate is not a G4 effect. Nothing about G4
#     sequence differs between the three lines: the DNA is identical. Only trans
#     factors differ.
# So non-replication is the informative outcome here, and it is the one this rule
# is designed to be able to report.
#
# THE CEILING IS MEASURED, NOT ASSUMED. Promoter ACTIVITY itself correlates
# strongly across these lines (measured in rule 06). The G4 EFFECT correlation is
# reported beside that ceiling, because "r = 0.4" means something very different
# when the activity ceiling is 0.92 than when it is 0.45.
#
# Inputs:   results/tables/promoter_effect_sizes.tsv.gz         (rule 21)
#           results/tables/fragment_effects_lmm.csv             (rule 21)
#           results/tables/strand_effects_lmm.csv               (rule 22)
#           results/tables/cross_cell_activity_correlation.csv  (rule 06, the ceiling)
# Outputs:  results/tables/cross_cell_replication_tests.csv
#           results/tables/cross_cell_effect_wide.tsv.gz
#           results/figures/10_replication/{effect_size_scatter,
#             lmm_beta_by_cell,replication_vs_ceiling}.{pdf,png}
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else "config/config.yaml"
source(file.path("scripts", "_shared", "helpers.R"))
cfg <- load_config(config_path)
ensure_dirs("results/tables", "results/figures/10_replication")
fig_root <- cfg$paths$figures %||% "results/figures"

pe_file <- tbl_path(cfg, "promoter_effect_sizes.tsv.gz")
if (!file.exists(pe_file))
  stop("rule-21 output missing — run `fragment_effects` first: ", pe_file)

cells    <- cfg$cell_lines
min_shared <- as.integer(cfg$cross_cell$min_promoters_shared %||% 100L)
pairs <- if (length(cells) >= 2) utils::combn(cells, 2, simplify = FALSE) else list()

test_rows <- list()
add_row <- function(...) test_rows[[length(test_rows) + 1L]] <<-
  data.frame(..., stringsAsFactors = FALSE)

# --- 1. Per-promoter effect sizes, wide -----------------------------------
message("[STEP 1] Per-promoter G4 effect sizes")
pe <- data.table::fread(pe_file, showProgress = FALSE)
if (!nrow(pe)) {
  warning(paste0(
    "promoter_effect_sizes.tsv.gz is empty, so replication cannot be assessed at ",
    "all. Every claim in this workflow then rests on a single cell line's estimate ",
    "with no independent check. Investigate rule 21 before reading anything else."),
    call. = FALSE)
  readr::write_csv(data.frame(), tbl_path(cfg, "cross_cell_replication_tests.csv"))
  data.table::fwrite(data.frame(), tbl_path(cfg, "cross_cell_effect_wide.tsv.gz"), sep = "\t")
  quit(status = 0)
}

wide <- data.table::dcast(pe, promoter_id + FEAT + gene_name ~ cell_line,
                          value.var = c("delta", "cohens_d", "n_with", "n_without"))
data.table::fwrite(wide, tbl_path(cfg, "cross_cell_effect_wide.tsv.gz"), sep = "\t")
message(sprintf("  %s promoters with an effect size in at least one cell line",
                format(nrow(wide), big.mark = ",")))

# --- 2. The activity ceiling, from rule 06 --------------------------------
ceil_file <- tbl_path(cfg, "cross_cell_activity_correlation.csv")
ceiling_tbl <- if (file.exists(ceil_file))
  readr::read_csv(ceil_file, show_col_types = FALSE) else data.frame()
get_ceiling <- function(a, b) {
  if (!nrow(ceiling_tbl)) return(NA_real_)
  cn <- names(ceiling_tbl)
  c1 <- cn[grepl("cell.*1|^cell_a$", cn)][1]; c2 <- cn[grepl("cell.*2|^cell_b$", cn)][1]
  rc <- cn[grepl("pearson", cn, ignore.case = TRUE)][1]
  if (any(is.na(c(c1, c2, rc)))) return(NA_real_)
  hit <- ceiling_tbl[(ceiling_tbl[[c1]] == a & ceiling_tbl[[c2]] == b) |
                       (ceiling_tbl[[c1]] == b & ceiling_tbl[[c2]] == a), ]
  if (!nrow(hit)) NA_real_ else as.numeric(hit[[rc]][1])
}

# --- 3. Pairwise replication ----------------------------------------------
message("[STEP 2] Pairwise replication of the per-promoter effect")
scatter_rows <- list()
for (pp in pairs) {
  a <- pp[1]; b <- pp[2]
  ca <- paste0("delta_", a); cb <- paste0("delta_", b)
  if (!all(c(ca, cb) %in% names(wide))) next
  d <- wide[is.finite(get(ca)) & is.finite(get(cb))]
  n <- nrow(d)
  if (n < min_shared) {
    warning(sprintf(paste0(
      "Only %d promoters have a G4 effect size in both %s and %s, below the %d ",
      "required by cross_cell.min_promoters_shared. The replication test is not run ",
      "for this pair, so this comparison contributes no evidence either way."),
      n, a, b, min_shared), call. = FALSE)
    next
  }
  pear <- safe_test(stats::cor.test(d[[ca]], d[[cb]], method = "pearson"), NULL)
  spear <- safe_test(stats::cor.test(d[[ca]], d[[cb]], method = "spearman", exact = FALSE), NULL)
  # Sign agreement is the crude but assumption-free version of the same question.
  sign_agree <- mean(sign(d[[ca]]) == sign(d[[cb]]))
  bt <- safe_test(stats::binom.test(sum(sign(d[[ca]]) == sign(d[[cb]])), n, p = 0.5), NULL)
  ceilr <- get_ceiling(a, b)

  add_row(test = "promoter_effect_replication", cell_a = a, cell_b = b, n = n,
          effect_size = if (is.null(pear)) NA_real_ else unname(pear$estimate),
          effect_label = "Pearson r between per-promoter G4 effect sizes",
          conf_low = if (is.null(pear)) NA_real_ else pear$conf.int[1],
          conf_high = if (is.null(pear)) NA_real_ else pear$conf.int[2],
          spearman_rho = if (is.null(spear)) NA_real_ else unname(spear$estimate),
          activity_ceiling_r = ceilr,
          p_value = if (is.null(pear)) NA_real_ else pear$p.value)
  add_row(test = "promoter_effect_sign_agreement", cell_a = a, cell_b = b, n = n,
          effect_size = sign_agree,
          effect_label = "fraction of promoters where the effect has the same sign in both lines (0.5 = chance)",
          conf_low = if (is.null(bt)) NA_real_ else bt$conf.int[1],
          conf_high = if (is.null(bt)) NA_real_ else bt$conf.int[2],
          spearman_rho = NA_real_, activity_ceiling_r = ceilr,
          p_value = if (is.null(bt)) NA_real_ else bt$p.value)

  message(sprintf("  %-6s vs %-6s n = %-7s r = %+.4f (activity ceiling %s)  sign agreement %.3f",
                  a, b, format(n, big.mark = ","),
                  if (is.null(pear)) NA_real_ else unname(pear$estimate),
                  if (is.finite(ceilr)) sprintf("%.3f", ceilr) else "unknown", sign_agree))

  set.seed(2026)
  keep <- if (n > 3e4) sample(n, 3e4) else seq_len(n)
  scatter_rows[[paste(a, b)]] <- data.frame(
    pair = sprintf("%s vs %s", a, b), x = d[[ca]][keep], y = d[[cb]][keep],
    stringsAsFactors = FALSE)
}

# --- 4. Do the model estimates agree? -------------------------------------
message("[STEP 3] Mixed-model estimates across cell lines")
lmm_all <- list()
for (f in c("fragment_effects_lmm.csv", "strand_effects_lmm.csv")) {
  p <- tbl_path(cfg, f)
  if (!file.exists(p)) next
  x <- suppressWarnings(readr::read_csv(p, show_col_types = FALSE))
  if (!nrow(x) || !"estimate_log2" %in% names(x)) next
  x$source <- sub("_lmm\\.csv$", "", f)
  lmm_all[[f]] <- x
}
lmm <- dplyr::bind_rows(lmm_all)
if (nrow(lmm)) {
  by_term <- lmm %>%
    dplyr::filter(is.finite(estimate_log2)) %>%
    dplyr::group_by(source, frame, term) %>%
    dplyr::summarise(n_cells = dplyr::n(),
                     mean_beta = mean(estimate_log2),
                     min_beta = min(estimate_log2), max_beta = max(estimate_log2),
                     all_same_sign = length(unique(sign(estimate_log2))) == 1,
                     .groups = "drop")
  for (i in seq_len(nrow(by_term))) {
    r <- by_term[i, ]
    add_row(test = "lmm_term_replication", cell_a = "ALL", cell_b = NA_character_,
            n = r$n_cells, effect_size = r$mean_beta,
            effect_label = sprintf("mean %s / %s beta across cell lines (log2); range %.4f to %.4f",
                                   r$source, r$term, r$min_beta, r$max_beta),
            conf_low = r$min_beta, conf_high = r$max_beta,
            spearman_rho = NA_real_, activity_ceiling_r = NA_real_,
            p_value = NA_real_)
  }
  disagreeing <- by_term %>% dplyr::filter(n_cells > 1, !all_same_sign)
  if (nrow(disagreeing))
    warning(sprintf(paste0(
      "%d model term(s) change SIGN between cell lines: %s. The DNA sequence is ",
      "identical in all three lines, so a G4 term that points one way in one line and ",
      "the other way in another is not measuring a property of the sequence. Treat ",
      "those terms as unreplicated and do not report a pooled estimate for them."),
      nrow(disagreeing),
      paste(sprintf("%s/%s", disagreeing$source, disagreeing$term), collapse = ", ")),
      call. = FALSE)
}

# --- 5. Tables -------------------------------------------------------------
tests <- dplyr::bind_rows(test_rows)
if (nrow(tests)) tests <- add_padj(tests)
readr::write_csv(tests, tbl_path(cfg, "cross_cell_replication_tests.csv"))

# --- 6. Figures ------------------------------------------------------------
message("[STEP 4] Figures")
sc <- dplyr::bind_rows(scatter_rows)
if (nrow(sc)) {
  lab <- tests %>% dplyr::filter(test == "promoter_effect_replication") %>%
    dplyr::mutate(pair = sprintf("%s vs %s", cell_a, cell_b))
  sc <- dplyr::left_join(sc, lab[, c("pair", "effect_size", "n", "activity_ceiling_r")],
                         by = "pair")
  sc$facet <- sprintf("%s\nr = %.3f (n = %s)", sc$pair, sc$effect_size,
                      format(sc$n, big.mark = ","))
  p_s <- ggplot(sc, aes(x = x, y = y)) +
    geom_hline(yintercept = 0, linetype = 3, colour = "grey60") +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey60") +
    geom_point(size = 0.4, alpha = 0.25, colour = "#7570B3") +
    geom_smooth(method = "lm", formula = y ~ x, colour = "#D95F02", se = FALSE,
                linewidth = 0.8) +
    facet_wrap(~facet) +
    labs(title = "Does the per-promoter G4 effect replicate across cell lines?",
         subtitle = paste0("Each point is one promoter's mean(activity | G4) - mean(activity | no G4). ",
                           "The DNA is identical in all three lines, so a low correlation here is ",
                           "evidence against a sequence-driven effect, not noise"),
         x = "Effect in the first cell line (log2)", y = "Effect in the second (log2)") +
    theme_pub()
  save_plot(p_s, "effect_size_scatter", "10_replication", fig_root, width = 12, height = 5)
}

if (nrow(lmm)) {
  lp <- lmm %>% dplyr::filter(is.finite(estimate_log2))
  lp$cell_line <- factor(lp$cell_line, levels = cells)
  lp$label <- sprintf("%s: %s (%s frame)", sub("_effects$", "", lp$source), lp$term, lp$frame)
  p_l <- ggplot(lp, aes(x = estimate_log2, y = label, colour = cell_line)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
    geom_errorbar(aes(xmin = conf_low, xmax = conf_high), orientation = "y",
                  width = 0.25, position = position_dodge(width = 0.6)) +
    geom_point(size = 2, position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = cell_palette(cfg), labels = cell_labels(cfg),
                        name = NULL, drop = FALSE) +
    labs(title = "Mixed-model G4 estimates, all cell lines side by side",
         subtitle = paste0("Within-promoter, covariate-adjusted, with Wald intervals. ",
                           "Read the overlap of the intervals and the consistency of the sign, ",
                           "not the p-values — with millions of fragments those are uninformative"),
         x = "Estimate (log2 activity, relative to no G4)", y = NULL) +
    theme_pub()
  save_plot(p_l, "lmm_beta_by_cell", "10_replication", fig_root, width = 11, height = 6)
}

rep_tab <- tests[tests$test == "promoter_effect_replication" &
                   is.finite(tests$activity_ceiling_r), ]
if (nrow(rep_tab)) {
  cd <- data.frame(
    pair = rep(sprintf("%s vs %s", rep_tab$cell_a, rep_tab$cell_b), 2),
    quantity = rep(c("Promoter ACTIVITY (the ceiling)", "The G4 EFFECT"),
                   each = nrow(rep_tab)),
    r = c(rep_tab$activity_ceiling_r, rep_tab$effect_size))
  p_c <- ggplot(cd, aes(x = pair, y = r, fill = quantity)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_text(aes(label = sprintf("%.3f", r)), position = position_dodge(width = 0.75),
              vjust = -0.4, size = 3.2) +
    scale_fill_manual(values = c("grey65", "#D95F02"), name = NULL) +
    coord_cartesian(ylim = c(min(0, min(cd$r)) - 0.05, 1.05)) +
    labs(title = "The G4 effect's replication, against the ceiling it could reach",
         subtitle = paste0("Promoter activity itself correlates strongly across these lines. ",
                           "The G4 effect's correlation is only interpretable next to that ceiling — ",
                           "the same number means different things under different ceilings"),
         x = NULL, y = "Pearson r between cell lines") +
    theme_pub()
  save_plot(p_c, "replication_vs_ceiling", "10_replication", fig_root, width = 9, height = 5)
}

message("\n26_cross_cell_replication.R done.")
