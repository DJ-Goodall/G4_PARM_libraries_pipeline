#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# verify/test_orientation_and_nulls.R
#
# The three pieces of NEW reasoning in Stages D, G and H, each checked on a
# synthetic fixture where the right answer is known by construction. None of these
# needs the pipeline to have run.
#
#   1. AUROC (rule 17). The Mann-Whitney form must give 1 for perfect separation,
#      0.5 for identical distributions, obey auroc(x,y) == 1 - auroc(y,x), and
#      handle ties with mid-ranks. A discrimination statistic that is subtly wrong
#      would silently pass or fail DeepG4's soft gate.
#
#   2. THE ORIENTATION ALGEBRA (rule 27). This is the headline test's whole
#      argument, and it is pure bookkeeping: get the sign wrong and the result
#      inverts without any error. Checked against a fixture built from first
#      principles rather than from the same expressions the script uses.
#
#   3. THE STRAND-SWAP NULL (rule 28). The claim is that exchanging a fragment's
#      template and non-template G4 counts is EXACTLY what flipping its cloned
#      orientation does. If that is not exact, the null permutes something the
#      library could not have produced and the control is not a control.
# ---------------------------------------------------------------------------

source(file.path("scripts", "_shared", "helpers.R"))

pass <- 0L; fail <- 0L
ok <- function(cond, label) {
  if (isTRUE(cond)) { cat("[PASS] ", label, "\n", sep = ""); pass <<- pass + 1L }
  else { cat("[FAIL] ", label, "\n", sep = ""); fail <<- fail + 1L }
}

# ===========================================================================
# 1. AUROC
# ===========================================================================
cat("\n-- AUROC (rule 17) --\n")
auroc <- function(pos, neg) {
  pos <- pos[is.finite(pos)]; neg <- neg[is.finite(neg)]
  if (!length(pos) || !length(neg)) return(NA_real_)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))
}

ok(isTRUE(all.equal(auroc(c(5, 6, 7), c(1, 2, 3)), 1)),
   "perfectly separated positives give AUROC = 1")
ok(isTRUE(all.equal(auroc(c(1, 2, 3), c(5, 6, 7)), 0)),
   "perfectly separated the wrong way gives AUROC = 0, so the statistic is directional")
ok(isTRUE(all.equal(auroc(c(1, 2, 3), c(1, 2, 3)), 0.5)),
   "identical distributions give AUROC = 0.5 (ties handled as mid-ranks)")

set.seed(7)
a <- stats::rnorm(400, 1); b <- stats::rnorm(500, 0)
ok(isTRUE(all.equal(auroc(a, b), 1 - auroc(b, a))),
   "auroc(x, y) == 1 - auroc(y, x)")

# Against an independent brute-force definition: P(pos > neg) + 0.5 P(pos == neg).
brute <- function(pos, neg) {
  g <- outer(pos, neg, ">"); e <- outer(pos, neg, "==")
  (sum(g) + 0.5 * sum(e)) / (length(pos) * length(neg))
}
sa <- round(stats::rnorm(60), 1); sb <- round(stats::rnorm(80), 1)  # rounding forces ties
ok(isTRUE(all.equal(auroc(sa, sb), brute(sa, sb))),
   "the rank form equals the brute-force P(pos > neg) + 0.5 P(tie), ties included")

# ===========================================================================
# 2. The orientation algebra (rule 27)
# ===========================================================================
cat("\n-- Orientation algebra (rule 27) --\n")
# Ground truth, built without using any of the script's expressions:
# a G4 on the genomic PLUS strand. Transcription in the reporter runs along the
# CLONED orientation. So in the plus-cloned copy the G-runs are on the strand
# being read as coding => NON-TEMPLATE; in the minus-cloned copy => TEMPLATE.
truth <- data.frame(
  cloned_strand = c("+", "-"),
  motif_genomic_strand = c("+", "+"),
  role = c("nontemplate", "template"),
  stringsAsFactors = FALSE)

# The script's own rule, from rule 20: on_template = motif_strand != cloned_strand.
derived_role <- ifelse(truth$motif_genomic_strand != truth$cloned_strand,
                       "template", "nontemplate")
ok(identical(derived_role, truth$role),
   "rule 20's on_template = (motif_strand != cloned_strand) reproduces the roles derived from first principles")

# Rule 27 recovers "how many G4s are on the genomic plus strand" from the
# reporter-frame counts. Build the reporter-frame counts from the truth, then
# check the recovery inverts it.
fx <- data.frame(
  cloned_strand = c("+", "-", "+", "-"),
  n_g4_template_reporter    = c(0L, 2L, 3L, 0L),
  n_g4_nontemplate_reporter = c(2L, 0L, 0L, 3L),
  # by construction: rows 1-2 are one interval with 2 G4s on genomic +,
  #                  rows 3-4 are one interval with 3 G4s on genomic -
  expect_plus  = c(2L, 2L, 0L, 0L),
  expect_minus = c(0L, 0L, 3L, 3L))
got_plus <- ifelse(fx$cloned_strand == "+", fx$n_g4_nontemplate_reporter,
                   fx$n_g4_template_reporter)
got_minus <- ifelse(fx$cloned_strand == "+", fx$n_g4_template_reporter,
                    fx$n_g4_nontemplate_reporter)
ok(identical(as.integer(got_plus), fx$expect_plus) &&
     identical(as.integer(got_minus), fx$expect_minus),
   "the genomic-strand G4 counts recovered from the reporter frame match the construction")

ok(all(tapply(got_plus, rep(1:2, each = 2), function(x) length(unique(x)) == 1L)),
   "the two clones of one interval agree on how many G4s sit on each genomic strand — the assertion rule 27 makes before testing anything")

# The sign convention: oriented_delta must mean "non-template minus template" in
# every row. Construct activities where the truth is imposed, not fitted.
NT <- 3.0; TP <- 1.0            # non-template worth 2.0 log2 more than template
mk <- function(g4_strand) {
  # activity of the plus-cloned copy and the minus-cloned copy
  if (g4_strand == "+") c(plus = NT, minus = TP) else c(plus = TP, minus = NT)
}
for (gs in c("+", "-")) {
  a <- mk(gs)
  delta <- a[["plus"]] - a[["minus"]]
  sign_i <- if (gs == "+") 1 else -1
  oriented <- delta * sign_i
  ok(isTRUE(all.equal(oriented, NT - TP)),
     sprintf("with the G4 on the genomic %s strand, oriented_delta recovers non-template minus template (= %+.1f)",
             gs, NT - TP))
}
# And the sign trick is doing work: without it the two cases cancel.
d_plus <- mk("+")[["plus"]] - mk("+")[["minus"]]
d_minus <- mk("-")[["plus"]] - mk("-")[["minus"]]
ok(isTRUE(all.equal(d_plus + d_minus, 0)) && !isTRUE(all.equal(d_plus, 0)),
   "unsigned deltas from the two G4 strands cancel exactly, so the sign correction is not cosmetic")

# ===========================================================================
# 3. The strand-swap null (rule 28)
# ===========================================================================
cat("\n-- Strand-swap null (rule 28) --\n")
# Claim: flipping cloned_strand is EXACTLY exchanging the two reporter-frame
# counts. Verify by recomputing the counts from scratch after the flip.
motif_strands <- c("+", "+", "-", "+", "-")     # one fragment's contained motifs
count_roles <- function(motifs, cloned) {
  on_template <- motifs != cloned
  c(template = sum(on_template), nontemplate = sum(!on_template))
}
c_plus  <- count_roles(motif_strands, "+")
c_minus <- count_roles(motif_strands, "-")
ok(c_plus[["template"]] == c_minus[["nontemplate"]] &&
     c_plus[["nontemplate"]] == c_minus[["template"]],
   "recomputing the roles after flipping the clone gives exactly the swapped counts, so the null permutes a dataset the library could have produced")

# The swap must preserve everything the null claims to preserve.
ok(sum(c_plus) == sum(c_minus),
   "the swap preserves the total number of G4s in the fragment (presence and count are untouched)")

# And the class relabelling that follows is a genuine swap, not a no-op.
mk_class <- function(t, nt) if (t == 0 && nt == 0) "none" else
  if (t > 0 && nt == 0) "template" else if (t == 0 && nt > 0) "nontemplate" else "both"
ok(mk_class(0L, 2L) == "nontemplate" && mk_class(2L, 0L) == "template",
   "swapping the counts of a single-strand fragment swaps its g4_class")
ok(mk_class(1L, 1L) == "both",
   "a fragment with G4s on both strands is class 'both' and the swap leaves it there, which is why rule 27 excludes those from the signed test")

# ===========================================================================
# 4. Config keys the new rules read must exist
# ===========================================================================
cat("\n-- Config contract --\n")
cfg_path <- if (file.exists("config/config.effective.yaml")) "config/config.effective.yaml" else
  "config/config.yaml"
cfg <- load_config(cfg_path)
need <- list(
  "sequences$deepg4_width" = cfg$sequences$deepg4_width,
  "sequences$deepg4_step" = cfg$sequences$deepg4_step,
  "deepg4$batch_size" = cfg$deepg4$batch_size,
  "deepg4$min_auroc" = cfg$deepg4$min_auroc,
  "deepg4$max_n_freq" = cfg$deepg4$max_n_freq,
  "g4sp$strict_sklearn_pin" = cfg$g4sp$strict_sklearn_pin,
  "g4sp$backfill_abstentions" = cfg$g4sp$backfill_abstentions,
  "calibration$min_controls_correct" = cfg$calibration$min_controls_correct,
  "dose_response$max_gam_rows" = cfg$dose_response$max_gam_rows,
  "orientation$min_pairs" = cfg$orientation$min_pairs,
  "negative_controls$n_permutations" = cfg$negative_controls$n_permutations,
  "cross_cell$min_promoters_shared" = cfg$cross_cell$min_promoters_shared,
  "deepg4$step_check" = cfg$deepg4$step_check,
  "deepg4$step_check_step" = cfg$deepg4$step_check_step)
missing <- names(need)[vapply(need, is.null, logical(1))]
ok(length(missing) == 0,
   sprintf("every config key the new rules read is present%s",
           if (length(missing)) paste0(" (MISSING: ", paste(missing, collapse = ", "), ")") else ""))

ok(identical(cfg$g4sp$backfill_abstentions, FALSE),
   "g4sp.backfill_abstentions is false — rule 16 refuses to run otherwise, and the back-fill it names is not implemented anywhere")

# `paths.rscript` must EXIST as a key even when null: null is the meaningful
# "use Rscript from PATH" sentinel, and the Snakefile reads it unconditionally.
ok("rscript" %in% names(cfg$paths),
   sprintf("paths.rscript is declared (currently %s) — the Snakefile pins the R interpreter through it",
           if (is.null(cfg$paths$rscript)) "null, i.e. Rscript from PATH" else
             sQuote(cfg$paths$rscript)))

# v1 is sequence-based only. This asserts the SCOPE, so re-adding an experimental
# layer without also updating the README and CHANGELOG trips a check.
ok(is.null(cfg$experimental_g4),
   "no experimental_g4 config block exists — v1 measures sequence potential only, and nothing reads a peak file from outside the repository")

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
