#!/usr/bin/env bash
# ============================================================================
# Fetch the public input data for G4_PARM_libraries_pipeline.
#
# The whole workflow reproduces from ONE file: the PARM focused-library (MH4) raw
# barcode count table from GEO GSE301246, hg19, ~190 MB. Everything else is
# reference annotation, fetched only with --refs.
#
#   data/raw/GSE301246/GSE301246_PARM_Training_Library_v2_MH4_raw_counts.txt.gz
#   data/reference/gencode.v19.annotation.gtf.gz          (--refs)
#   data/reference/hg19_CAGE_peaks_phase1and2.bed.gz      (--refs)
#   external/G4ShapePredictor/                            (--refs, git clone)
#
# Files whose size already matches data/geo_manifest.tsv are skipped, and partial
# downloads are resumed, so re-running after an interruption is safe. A file with
# no recorded size cannot be verified -- regenerate the manifest with network
# access if you see that warning.
#
# Already have the data somewhere else? Do NOT copy it. Point the workflow at it
# with a local overlay: cp config/config.local.example.yaml config/config.local.yaml
#
# Usage:
#   scripts/01_download_data.sh                 # the count table only
#   scripts/01_download_data.sh --refs          # + reference annotation + G4SP clone
#   scripts/01_download_data.sh --dry-run       # show the plan, download nothing
#   scripts/01_download_data.sh --kind reference
#   scripts/01_download_data.sh --help
# ============================================================================
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="$REPO_ROOT/data/geo_manifest.tsv"
RAW_DIR="$REPO_ROOT/data/raw/GSE301246"
REF_DIR="$REPO_ROOT/data/reference"
G4SP_URL="https://github.com/donn-liew/G4ShapePredictor"
G4SP_DIR="$REPO_ROOT/external/G4ShapePredictor"

want_refs=0
dry_run=0
kind_filter=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --refs)     want_refs=1; shift ;;
    --dry-run)  dry_run=1; shift ;;
    --kind)     kind_filter="$2"; shift 2 ;;
    -h|--help)  sed -n '2,31p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

command -v curl >/dev/null 2>&1 || { echo "curl is required but not installed." >&2; exit 1; }
[[ -f "$MANIFEST" ]] || {
  echo "Manifest not found: $MANIFEST" >&2
  echo "Generate it first: Rscript scripts/00_build_manifest.R config/config.yaml" >&2
  exit 1
}

# --- helpers ---------------------------------------------------------------
file_size() {
  [[ -f "$1" ]] && { stat -c%s "$1" 2>/dev/null || stat -f%z "$1" 2>/dev/null; } || echo 0
}

failed=0

# Resumable, size-verified fetch. A recorded size is treated as authoritative:
# a file that exists at exactly that size is complete and is skipped; anything
# else is resumed with --continue-at - and re-checked afterwards.
fetch() {
  local url="$1" dest="$2" expected="${3:-0}" name
  name="$(basename "$dest")"
  mkdir -p "$(dirname "$dest")"

  if [[ "$expected" != "NA" && -n "$expected" && "$expected" != "0" && -f "$dest" ]]; then
    if [[ "$(file_size "$dest")" == "$expected" ]]; then
      echo "  [skip] $name (already complete)"
      return 0
    fi
  fi
  if [[ $dry_run -eq 1 ]]; then
    printf '  [plan] %s\n         <- %s\n' "$name" "$url"
    return 0
  fi

  echo "  [get ] $name"
  if ! curl --fail --location --retry 3 --retry-delay 5 --continue-at - \
            --progress-bar --output "$dest" "$url"; then
    echo "  WARNING: download failed: $url" >&2
    failed=$((failed + 1))
    return 1
  fi
  if [[ "$expected" != "NA" && -n "$expected" && "$expected" != "0" ]]; then
    local actual; actual="$(file_size "$dest")"
    if [[ "$actual" != "$expected" ]]; then
      echo "  WARNING: size mismatch for $name: got $actual bytes, expected $expected" >&2
      failed=$((failed + 1))
      return 1
    fi
  else
    echo "  NOTE: no recorded size for $name; completeness not verified." >&2
  fi
  return 0
}

# --- which kinds to fetch --------------------------------------------------
if [[ -n "$kind_filter" ]]; then
  kinds="$kind_filter"
elif [[ $want_refs -eq 1 ]]; then
  kinds="counts reference"
else
  kinds="counts"
fi

# --- fetch ------------------------------------------------------------------
# Manifest columns: file url bytes kind library note
#
# A non-NA `library` becomes a subdirectory, so a multi-file resource (the 23
# per-chromosome TSS selection BEDs) lands in one place instead of scattering
# across data/reference/. config/config.yaml refers to that subdirectory by name,
# so the grouping is part of the contract, not cosmetic.
for kind in $kinds; do
  rows=$(awk -F'\t' -v k="$kind" 'NR>1 && $4==k {print $1"\t"$2"\t"$3"\t"$5}' "$MANIFEST")
  [[ -z "$rows" ]] && { echo; echo "$kind: nothing in the manifest"; continue; }

  n=$(printf '%s\n' "$rows" | wc -l | tr -d ' ')
  mb=$(printf '%s\n' "$rows" | awk -F'\t' '$3!="NA" {s+=$3} END {printf "%.0f", s/1048576}')
  case "$kind" in
    counts)    root="$RAW_DIR" ;;
    reference) root="$REF_DIR" ;;
    *)         root="$REF_DIR" ;;
  esac
  echo
  echo "$kind: $n file(s), ${mb} MB  ->  $root"

  while IFS=$'\t' read -r filename url bytes library; do
    dest_dir="$root"
    if [[ -n "$library" && "$library" != "NA" && "$kind" != "counts" ]]; then
      dest_dir="$root/$library"
    fi
    fetch "$url" "$dest_dir/$filename" "$bytes" || true
  done <<< "$rows"
done

# --- G4ShapePredictor clone -------------------------------------------------
# Not a download: the model pickles come from the upstream git repository. Kept
# under external/ (git-ignored) and read by the python rules 16, 18a, 18b via
# paths.g4sp_repo. If you already have a clone, point config.local.yaml at it
# instead of cloning again.
if [[ $want_refs -eq 1 || "$kinds" == *reference* ]]; then
  echo
  if [[ -d "$G4SP_DIR/.git" ]]; then
    echo "G4ShapePredictor: [skip] already cloned at $G4SP_DIR"
  elif [[ $dry_run -eq 1 ]]; then
    printf 'G4ShapePredictor: [plan] git clone --depth 1 %s\n                         -> %s\n' \
      "$G4SP_URL" "$G4SP_DIR"
  elif command -v git >/dev/null 2>&1; then
    echo "G4ShapePredictor: [get ] git clone --depth 1 $G4SP_URL"
    mkdir -p "$(dirname "$G4SP_DIR")"
    if ! git clone --depth 1 "$G4SP_URL" "$G4SP_DIR"; then
      echo "  WARNING: clone failed. The topology rules (16, 18a, 18b) will not run." >&2
      failed=$((failed + 1))
    fi
  else
    echo "  WARNING: git not found; skipping the G4ShapePredictor clone." >&2
    failed=$((failed + 1))
  fi
fi

echo
if [[ $failed -gt 0 ]]; then
  echo "WARNING: $failed item(s) did not complete. Re-run to resume." >&2
  exit 1
fi
if [[ $dry_run -eq 1 ]]; then
  echo "Dry run only; nothing was downloaded."
else
  echo "Done. Next: snakemake -n"
fi
