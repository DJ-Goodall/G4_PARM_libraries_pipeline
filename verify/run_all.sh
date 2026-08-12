#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Run every verification check.
#
# These are REASONING checks, not a pipeline run. None of them needs the cache,
# the figures or a long computation; the heaviest reads a few hundred thousand
# rows of the count table if it happens to be present. The whole suite takes
# about a minute.
#
# From the repository root:
#   bash verify/run_all.sh
#
# On Windows, point RSCRIPT at your R installation if it is not on PATH:
#   RSCRIPT="/c/Program Files/R/R-4.5.1/bin/Rscript.exe" bash verify/run_all.sh
#
# Exits non-zero if ANY check fails. (The ancestor pipeline's harness reported
# success unconditionally; that defect is fixed here and the exit code is the
# whole point of running this in CI or before a release.)
# ---------------------------------------------------------------------------
set -uo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1

# ---------------------------------------------------------------------------
# Choose an R interpreter, and VALIDATE it before using it.
#
# The previous version only looked past `Rscript` on PATH when that command did not
# exist. That is the wrong test: the failure mode in practice is an `Rscript` that
# exists and runs but resolves to a library without the Bioconductor stack, so every
# check dies with "there is no package called 'Biostrings'" and the output gives no
# hint which R was responsible. So: try each candidate, actually load three packages
# from three different sources, and take the first one that works. Then PRINT what
# was chosen, so any future paste of this output is self-diagnosing.
# ---------------------------------------------------------------------------
# NOTE: kept on ONE line deliberately. `Rscript -e` treats each -e as a single
# line of input, so an expression wrapped across lines fails with "unexpected end
# of input" -- which would make every candidate look unusable.
PROBE='q(status=as.integer(!all(vapply(c("data.table","ggplot2","Biostrings"),requireNamespace,logical(1),quietly=TRUE))))'

# NOT --vanilla. The probe must invoke R exactly as the workflow does, and the
# Snakefile runs `Rscript scripts/NN_*.R` with no flags. --vanilla adds
# --no-environ and --no-site-file, so it can drop an R_LIBS_USER or an
# Rprofile.site that the real run would have had -- declaring an interpreter
# unusable that works perfectly under Snakemake. That is what happened: the
# workflow ran 9 rules through the same `Rscript` this script had just rejected.
# Failures are captured rather than discarded, so the reason is printable below.
PROBE_ERR=""
usable() { PROBE_ERR="$("$1" -e "$PROBE" 2>&1)"; }

candidates=()
[[ -n "${RSCRIPT:-}" ]] && candidates+=("$RSCRIPT")          # explicit override wins
# paths.rscript from the config, if the workflow has been pointed at a specific R:
# verify should validate the same interpreter the run will use, not a different one.
if [[ -f config/config.local.yaml || -f config/config.yaml ]]; then
  cfg_r="$(sed -n 's/^[[:space:]]*rscript:[[:space:]]*"\(.*\)".*/\1/p' \
            config/config.local.yaml config/config.yaml 2>/dev/null | head -1)"
  [[ -n "${cfg_r:-}" ]] && candidates+=("$cfg_r")
fi
# An activated conda env ships its own R; prefer it over a system install, since
# it is the one `Rscript` resolves to inside that env.
[[ -n "${CONDA_PREFIX:-}" ]] && candidates+=("$CONDA_PREFIX/lib/R/bin/Rscript.exe" \
                                             "$CONDA_PREFIX/Scripts/Rscript.exe")
command -v Rscript >/dev/null 2>&1 && candidates+=("$(command -v Rscript)")
# Descending version order, so a newer R is preferred over an older one.
while IFS= read -r cand; do
  [[ -x "$cand" ]] && candidates+=("$cand")
done < <(ls -d /c/Program\ Files/R/R-*/bin/Rscript.exe 2>/dev/null | sort -rV)

CHOSEN=""
declare -a tried=() reasons=()
for cand in "${candidates[@]}"; do
  if usable "$cand"; then CHOSEN="$cand"; break; fi
  tried+=("$cand")
  # Keep the first line of whatever R (or the shell) said. The previous version sent
  # this to /dev/null, so a real diagnosis -- a missing package name, a bad R_HOME,
  # "No such file" -- was thrown away and every candidate looked identically broken.
  reasons+=("$(printf '%s' "${PROBE_ERR:-no output}" | tr -d '\r' | grep -v '^$' | head -1)")
done

if [[ -z "$CHOSEN" ]]; then
  echo "===========================================================================" >&2
  echo "  No usable R interpreter found." >&2
  echo "===========================================================================" >&2
  echo "Tried, in order (with what each one said):" >&2
  for i in "${!tried[@]}"; do
    echo "  ${tried[$i]}" >&2
    echo "      -> ${reasons[$i]}" >&2
  done
  echo >&2
  echo "Each of these either does not exist or cannot load data.table, ggplot2 and" >&2
  echo "Biostrings. That is usually the WRONG INTERPRETER rather than missing" >&2
  echo "packages -- an R that resolves to a different library sees only its ~30 base" >&2
  echo "packages. To find out which R you have and what it can see:" >&2
  echo "  Rscript envs/install_r_packages.R --check" >&2
  echo >&2
  echo "Then either install into that R:" >&2
  echo "  Rscript envs/install_r_packages.R" >&2
  echo "or point this script and the workflow at the right one:" >&2
  echo "  RSCRIPT=\"/c/Program Files/R/R-4.5.1/bin/Rscript.exe\" bash verify/run_all.sh" >&2
  echo "  # and set paths.rscript in config/config.yaml (or config.local.yaml)" >&2
  exit 1
fi
RSCRIPT="$CHOSEN"

echo "==========================================================================="
echo "  R interpreter"
echo "==========================================================================="
echo "  $RSCRIPT"
# One -e per line, for the same reason as PROBE above. No --vanilla, so the banner
# reports the libPaths the workflow will actually see.
"$RSCRIPT" \
  -e 'cat("  version:  ", as.character(getRversion()), "\n", sep="")' \
  -e 'cat("  R.home(): ", R.home(), "\n", sep="")' \
  -e 'cat("  libPaths: ", paste(.libPaths(), collapse="\n            "), "\n", sep="")' \
  2>/dev/null

fail=0

banner() {
  echo
  echo "==========================================================================="
  echo "  $1"
  echo "==========================================================================="
}

run () {
  banner "$1"
  # Drop the "package was built under R version" chatter, keep everything else.
  "$RSCRIPT" "$2" 2>&1 | grep -v "built under R version"
  rc=${PIPESTATUS[0]}
  if [ "$rc" -ne 0 ]; then
    echo "!! FAILED: $2 (exit $rc)"
    fail=1
  fi
}

# --- 0. Every script must parse -------------------------------------------
banner "Syntax check: every R script parses"
parse_fail=0
for f in scripts/*.R scripts/_shared/*.R verify/*.R envs/*.R; do
  [[ -e "$f" ]] || continue
  if ! "$RSCRIPT" -e "invisible(parse('$f'))" >/dev/null 2>&1; then
    echo "[FAIL] $f does not parse"
    parse_fail=1
  fi
done
if [ "$parse_fail" -eq 0 ]; then
  n=$(ls scripts/*.R scripts/_shared/*.R verify/*.R envs/*.R 2>/dev/null | wc -l | tr -d ' ')
  echo "[PASS] all $n R scripts parse"
else
  fail=1
fi

# --- 1. Shell scripts must parse ------------------------------------------
banner "Syntax check: shell scripts"
sh_fail=0
for f in scripts/*.sh verify/*.sh; do
  [[ -e "$f" ]] || continue
  if ! bash -n "$f" 2>/dev/null; then
    echo "[FAIL] $f does not parse"
    sh_fail=1
  fi
done
if [ "$sh_fail" -eq 0 ]; then echo "[PASS] all shell scripts parse"; else fail=1; fi

# --- 2. The checks proper -------------------------------------------------
run "G4Hunter: antisymmetry, literature controls, max-vs-mean" verify/test_g4hunter.R
run "Normalisation: matches normalize_counts.py; the pDNA column contract" verify/test_normalization.R
run "Promoter geometry: TSS placement is correct on BOTH strands" verify/test_promoter_geometry.R
run "AUROC, the orientation algebra, and the strand-swap null" verify/test_orientation_and_nulls.R

# --- Summary --------------------------------------------------------------
echo
echo "==========================================================================="
if [ "$fail" -eq 0 ]; then
  echo "  ALL CHECKS PASSED"
else
  echo "  SOME CHECKS FAILED"
fi
echo "==========================================================================="
exit "$fail"
