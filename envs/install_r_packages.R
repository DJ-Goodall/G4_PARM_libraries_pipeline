#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Install (or check) every R package the workflow needs, and report exactly which
# R interpreter and which library paths were used.
#
#   Rscript envs/install_r_packages.R                       # install what is missing
#   Rscript envs/install_r_packages.R --check               # report only, install nothing
#   Rscript envs/install_r_packages.R --check --report P    # ...and write the report to P
#
# The package list below is the set actually referenced by scripts/ (library() /
# requireNamespace() / pkg::fun calls), not a superset. It lives here and nowhere
# else, so the preflight gate and the installer can never disagree about what the
# workflow needs.
#
# WHY THIS REPORTS THE INTERPRETER, NOT JUST THE PACKAGES. `Rscript` on PATH is not
# a stable choice of R. On a machine with more than one R installed, or with R
# reaching the shell through a profile rather than the system PATH, the R that runs
# can resolve to a different library and appear to be missing the whole
# Bioconductor stack. That failure is indistinguishable from "nothing is installed"
# unless the interpreter and its .libPaths() are printed — so they always are, and
# `config paths.rscript` exists to pin the choice.
#
# `--check` exits 1 when anything is missing, so it can gate a long run. The
# Snakefile's `preflight` rule does exactly that, and every R rule's root depends
# on it:
#   Rscript envs/install_r_packages.R --check && snakemake --cores 4
#
# On native Windows this installs into your system R library — bioconda has no
# Windows builds of the Bioconductor genomics stack, so conda cannot provide it
# (see README, "Installation"). On Linux/macOS/WSL you may prefer the conda route:
#   conda env create -f envs/r_g4_hg19.yaml
# The two routes are a paired duo; keep them in step.
# ---------------------------------------------------------------------------

args       <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args
report_at  <- if ("--report" %in% args) args[[which(args == "--report") + 1L]] else NA_character_

cran <- c(
  # data wrangling / IO. data.table is not optional here: the MH4 count table is
  # millions of rows and every stage reads or writes it with fread/fwrite.
  "data.table", "dplyr", "tidyr", "readr", "stringr", "tibble", "purrr",
  "yaml", "jsonlite", "R.utils", "remotes",
  # plotting
  "ggplot2", "cowplot", "ggpubr", "ggrepel", "patchwork", "pheatmap",
  "RColorBrewer", "scales", "viridis", "hexbin",
  # stats / modelling. AUROC is computed from ranks in scripts/17_deepg4_sanity.R
  # rather than with pROC, so pROC is deliberately NOT a dependency.
  "lme4", "lmerTest", "mgcv", "matrixStats",
  # python bridge for the DeepG4 rule
  "reticulate"
)

bioc <- c(
  # core infrastructure
  "BiocGenerics", "S4Vectors", "IRanges", "GenomeInfoDb", "GenomicRanges",
  # sequence / annotation. rtracklayer reads the GENCODE GTF and BED files in
  # scripts/04_build_promoters.R.
  "Biostrings", "BSgenome", "rtracklayer", "GenomicFeatures", "pqsfinder",
  # hg19: the PARM MH4 count table is deposited in hg19 and MPRA fragments are
  # never lifted, so there is exactly one genome build in play.
  "BSgenome.Hsapiens.UCSC.hg19", "TxDb.Hsapiens.UCSC.hg19.knownGene"
)

github <- c(DeepG4 = "raphaelmourad/DeepG4")

# --- reporting -------------------------------------------------------------
# Every line goes to stdout AND is accumulated, so --report can write the same
# text to a file that survives as a run artefact.
.lines <- character(0)
msg <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  .lines <<- c(.lines, s)
}
finish <- function(status) {
  if (!is.na(report_at)) {
    dir.create(dirname(report_at), recursive = TRUE, showWarnings = FALSE)
    writeLines(.lines, report_at)
  }
  quit(status = status)
}

# --- 1. Which R is this, exactly? -----------------------------------------
# as.character() is required: getRversion() returns an R_system_version, which is
# list-based, and cat() cannot handle a list.
msg("=== R interpreter ===")
msg("R version:    ", as.character(getRversion()))
msg("R.home():     ", R.home())
msg("executable:   ", file.path(R.home("bin"), "Rscript"))
msg("R_LIBS_USER:  ", if (nzchar(Sys.getenv("R_LIBS_USER"))) Sys.getenv("R_LIBS_USER") else "(unset)")
msg("R_LIBS:       ", if (nzchar(Sys.getenv("R_LIBS"))) Sys.getenv("R_LIBS") else "(unset)")
msg("library paths searched, in order:")
for (p in .libPaths()) msg("  ", p, if (dir.exists(p)) "" else "   [DOES NOT EXIST]")

installed      <- rownames(installed.packages())
missing_cran   <- setdiff(cran, installed)
missing_bioc   <- setdiff(bioc, installed)
missing_github <- names(github)[!names(github) %in% installed]
n_missing <- length(missing_cran) + length(missing_bioc) + length(missing_github)

msg("")
msg("=== package availability ===")
msg("packages visible: ", length(installed))
msg("CRAN:         ", length(cran) - length(missing_cran), "/", length(cran), " present")
msg("Bioconductor: ", length(bioc) - length(missing_bioc), "/", length(bioc), " present")
msg("GitHub:       ", length(github) - length(missing_github), "/", length(github), " present")

if (n_missing == 0) {
  msg("")
  msg("All packages present — this R can run the workflow.")
  if (check_only || !is.na(report_at)) {
    msg("")
    msg("=== sessionInfo() ===")
    si <- utils::capture.output(utils::sessionInfo())
    for (l in si) msg(l)
  }
  finish(0)
}

msg("")
if (length(missing_cran))   msg("Missing from CRAN:         ", paste(missing_cran, collapse = ", "))
if (length(missing_bioc))   msg("Missing from Bioconductor: ", paste(missing_bioc, collapse = ", "))
if (length(missing_github)) msg("Missing from GitHub:       ", paste(missing_github, collapse = ", "))

if (check_only) {
  # The diagnosis that matters. A long missing list from an R that sees only its
  # base library is a WRONG-INTERPRETER problem, not a missing-package problem, and
  # installing into it would be the wrong fix.
  msg("")
  if (length(installed) < 60) {
    msg("NOTE: only ", length(installed), " packages are visible to this R at all, which is ",
        "about the size of a bare base installation.")
    msg("      That points at the INTERPRETER, not at missing packages: this R is ",
        "probably not the one the stack was installed into.")
    msg("      Compare the library paths above with the R you installed into, then pin ",
        "the right one in config/config.yaml:")
    msg("        paths:")
    msg("          rscript: \"C:/Program Files/R/R-4.5.1/bin/Rscript.exe\"")
    msg("      (or set it in config/config.local.yaml, or export RSCRIPT=... for ",
        "verify/run_all.sh)")
  } else {
    msg("To install them into THIS R (the one reported above):")
    msg("  \"", file.path(R.home("bin"), "Rscript"), "\" envs/install_r_packages.R")
  }
  msg("")
  msg("--check given: no packages installed.")
  finish(1)
}

if (length(missing_cran)) {
  msg("")
  msg("Installing CRAN packages...")
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (length(missing_bioc)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  msg("")
  msg("Installing Bioconductor packages (BSgenome.Hsapiens.UCSC.hg19 is ~800 MB)...")
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

if (length(missing_github)) {
  # DeepG4 is not on CRAN or Bioconductor. It needs TensorFlow/Keras through
  # reticulate at run time — see config/config.yaml: deepg4.reticulate_condaenv.
  # If this step or TensorFlow fails, only the predicted-folding layer (rules 15,
  # 17, 25) is lost; the G4 calls still come from pqsfinder + G4Hunter and topology
  # still comes from G4ShapePredictor.
  msg("")
  msg("Installing GitHub packages...")
  for (pkg in missing_github) {
    msg("  ", pkg, " <- ", github[[pkg]])
    tryCatch(remotes::install_github(github[[pkg]], upgrade = "never"),
             error = function(e) warning("failed to install ", pkg, ": ",
                                         conditionMessage(e), call. = FALSE))
  }
}

still_missing <- setdiff(c(cran, bioc, names(github)), rownames(installed.packages()))
if (length(still_missing)) {
  msg("")
  msg("Still missing after installation: ", paste(still_missing, collapse = ", "))
  finish(1)
}
msg("")
msg("All packages installed. Next: conda activate G4; snakemake -n")
finish(0)
