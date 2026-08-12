#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# verify/test_g4hunter.R
#
# Assert the properties the G4Hunter implementation is relied on for. Needs no
# pipeline output and no genome: it runs on the hand-curated control table and on
# synthetic sequence, in a second.
#
#   1. Reverse-complement antisymmetry. g4_hunter_max(revcomp(s)) == -g4_hunter_max(s)
#      EXACTLY. This is the property that lets the workflow read strand off the
#      SIGN of a single forward-strand pass, with no reverse pass anywhere. If it
#      ever fails, every strand call in the workflow is unfounded.
#   2. Literature controls are called. Known G4s embedded in neutral flank must
#      score positive; their reverse complements must score negative.
#   3. The sliding maximum beats the window mean at detecting an embedded motif.
#      This is the measured justification for using the max, and it is asserted
#      rather than asserted-in-a-comment.
#   4. Random sequence scores near zero, so the sign carries information.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(Biostrings) })
source(file.path("scripts", "_shared", "helpers.R"))

pass <- 0L; fail <- 0L
ok <- function(cond, label) {
  if (isTRUE(cond)) { cat("[PASS] ", label, "\n", sep = ""); pass <<- pass + 1L }
  else { cat("[FAIL] ", label, "\n", sep = ""); fail <<- fail + 1L }
}

controls_path <- "data/known_g4_controls.tsv"
if (!file.exists(controls_path))
  stop("Control table missing: ", controls_path)
ctl <- read.delim(controls_path, stringsAsFactors = FALSE)
cat("Control G4s: ", nrow(ctl), "\n", sep = "")

FLANK <- paste(rep("AT", 250), collapse = "")   # neutral, G4Hunter-zero flank
embed <- function(s) paste0(FLANK, s, FLANK)

# --- 1. Reverse-complement antisymmetry -----------------------------------
rc <- function(s) as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
seqs <- c(ctl$sequence, embed(ctl$sequence[1]),
          paste(rep("GGGA", 12), collapse = ""),
          paste(rep("CCCT", 12), collapse = ""))
d_max <- vapply(seqs, function(s) g4_hunter_max(s) + g4_hunter_max(rc(s)),
                numeric(1), USE.NAMES = FALSE)
ok(all(abs(d_max) < 1e-9),
   sprintf("g4_hunter_max(revcomp(s)) == -g4_hunter_max(s) for all %d sequences (max |sum| = %.2e)",
           length(seqs), max(abs(d_max))))

d_mean <- vapply(seqs, function(s) g4_hunter_mean(s) + g4_hunter_mean(rc(s)),
                 numeric(1), USE.NAMES = FALSE)
ok(all(abs(d_mean) < 1e-9),
   sprintf("the same antisymmetry holds for the window mean (max |sum| = %.2e)",
           max(abs(d_mean))))

# --- 2. Literature controls are called ------------------------------------
emb <- vapply(ctl$sequence, function(s) g4_hunter_max(embed(s)), numeric(1),
              USE.NAMES = FALSE)
ok(all(emb > 0),
   sprintf("all %d literature G4s score POSITIVE when embedded in 500 bp of neutral flank (min %.3f)",
           nrow(ctl), min(emb)))

emb_rc <- vapply(ctl$sequence, function(s) g4_hunter_max(embed(rc(s))), numeric(1),
                 USE.NAMES = FALSE)
ok(all(emb_rc < 0),
   sprintf("their reverse complements all score NEGATIVE, i.e. the sign identifies the G-rich strand (max %.3f)",
           max(emb_rc)))

# --- 3. Sliding max beats the window mean ---------------------------------
# The point of using the max: a 25 nt motif inside 500 bp of flank must remain
# detectable. The mean dilutes it by construction.
mn <- vapply(ctl$sequence, function(s) g4_hunter_mean(embed(s)), numeric(1),
             USE.NAMES = FALSE)
ok(all(abs(emb) > abs(mn)),
   sprintf("the sliding max retains more signal than the window mean for every control (median |max| %.3f vs |mean| %.3f)",
           stats::median(abs(emb)), stats::median(abs(mn))))
ok(stats::median(abs(emb)) > 4 * stats::median(abs(mn)),
   sprintf("and by a wide margin: median |max| is %.1fx the median |mean|",
           stats::median(abs(emb)) / stats::median(abs(mn))))

# --- 4. Random sequence is near zero -------------------------------------
set.seed(2026)
rnd <- vapply(seq_len(200), function(i)
  g4_hunter_max(paste(sample(c("A", "C", "G", "T"), 400, replace = TRUE), collapse = "")),
  numeric(1))
ok(stats::median(abs(rnd)) < stats::median(abs(emb)),
   sprintf("random 400 bp sequence scores lower than the embedded controls (median |score| %.3f vs %.3f)",
           stats::median(abs(rnd)), stats::median(abs(emb))))
# A sanity bound on the calibration story: the literature 1.2 cutoff is NOT a
# 5%-FPR threshold on a 400 bp sliding maximum, which is why rule 14 calibrates.
fpr_12 <- mean(abs(rnd) >= 1.2)
cat(sprintf("       (note: %.1f%% of random 400 bp windows reach |score| >= 1.2, ",
            100 * fpr_12),
    "the literature cutoff — hence the calibration in rule 14)\n", sep = "")

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
