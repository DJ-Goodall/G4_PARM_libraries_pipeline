# G4_PARM_libraries_pipeline

**Do G-quadruplexes change autonomous promoter activity, and does it matter which strand they are on?**

[![MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.0-brightgreen.svg)](https://snakemake.readthedocs.io)
[![R](https://img.shields.io/badge/R-4.5.1-blue.svg)](https://www.r-project.org/)
[![data CC-BY-4.0](https://img.shields.io/badge/data-CC--BY--4.0-lightgrey.svg)](LICENSE-DATA.md)

A Snakemake workflow that takes the published raw barcode counts of the PARM
focused promoter MPRA (library MH4, GEO **GSE301246**, hg19), normalises them to
fragment- and promoter-level activity for **HepG2, K562 and U2OS**, calls
G-quadruplexes **one strand at a time**, and asks whether a fragment containing a
G4 behaves differently from a fragment of the *same promoter* that does not.

The design works because the library tiles each promoter densely: a median of
**194 overlapping fragments per promoter window**. That makes the G4 comparison a
*within-promoter* one, holding promoter identity fixed by construction — which is
where the signal is. A promoter-level correlation on the same data is close to
nothing.

Everything derives from **one 190 MB public download**. One command fetches it,
one command reproduces every table and figure. Twenty-two numbered scripts, one
configuration file, no hidden state — and nothing is read from any other repository
on your machine.

## Quickstart

```bash
git clone https://github.com/DJ-Goodall/G4_PARM_libraries_pipeline.git
cd G4_PARM_libraries_pipeline

# 1. software (once)
Rscript envs/install_r_packages.R          # CRAN + Bioconductor (hg19) + DeepG4
conda create -n G4 -c conda-forge -c bioconda snakemake
conda env create -f envs/g4sp.yaml         # G4ShapePredictor python (pinned)

# 2. data (~230 MB: the count table + reference annotation)
Rscript scripts/00_build_manifest.R config/config.yaml   # needs network
bash scripts/01_download_data.sh --refs                  # or .\scripts\01_download_data.ps1 -Refs

# 3. check the logic before spending time on the data
bash verify/run_all.sh                     # ~1 min, no heavy inputs; names the R it used

# 4. run
conda activate G4
snakemake --cores 1 preflight              # 2 s: proves this R can run the workflow
snakemake -n                               # dry run: what would execute
snakemake --cores 4                        # full run
```

**If anything reports `there is no package called 'Biostrings'`, it is the wrong R,
not a missing package.** `Rscript` on PATH is not a stable choice of interpreter:
with more than one R installed, or with R reaching your shell through a profile
rather than the system PATH, it can resolve to an R whose `.libPaths()` holds only
its ~30 base packages. `results/tables/session_info.txt` (written by the `preflight`
rule) records exactly which interpreter ran and which libraries it searched. Pin it
with `paths.rscript` in `config/config.yaml` or `config/config.local.yaml`.

| Input | Where it comes from | Automatic? |
|---|---|---|
| MH4 raw barcode counts (190 MB) | GEO GSE301246 | `01_download_data.sh` |
| Authors' TSS selection, 23 BEDs | `vansteensellab/PARM_preprocessing_pipeline` | `01_download_data.sh --refs` |
| GENCODE v19 GTF, FANTOM5 CAGE peaks | GENCODE / FANTOM5 | `01_download_data.sh --refs` |
| G4ShapePredictor model pickles | upstream git clone | `01_download_data.sh --refs` |
| hg19 reference sequence | `BSgenome.Hsapiens.UCSC.hg19` | `envs/install_r_packages.R` |

Caveats worth stating plainly: you get the same tables and figures, and the
numbers are reproducible because every subsampling step has a fixed seed — but
agreement to the last decimal depends on matching package versions
(R 4.5.1 / Bioconductor 3.21 here). The workflow re-derives activity from raw
counts rather than reading the deposited normalised values, so its numbers are
*ours*, not the study's; `docs/decisions/` records where a judgement had to be made
and `verify/` re-derives the load-bearing ones.

## Contents

- [Biological system](#biological-system)
- [What the workflow does](#what-the-workflow-does)
- [Repository layout](#repository-layout)
- [Data availability](#data-availability)
- [Installation](#installation)
- [Running the workflow](#running-the-workflow)
- [Configuration](#configuration)
- [Outputs](#outputs)
- [Limitations](#limitations)
- [Selected results](#selected-results)
- [Reproducibility notes](#reproducibility-notes)
- [Citation](#citation)
- [License](#license)

---

## Biological system

| Property | Value |
|---|---|
| Assay | Massively parallel reporter assay (MPRA), episomal, barcoded |
| Library | PARM focused library **MH4**, hybridisation-capture over promoter windows |
| Reference genome | **hg19** (as deposited; MPRA fragments are never lifted) |
| Promoter windows | 30,607 TSSs, −300/+100, stranded (401 bp) |
| Cell lines analysed | HepG2, K562, U2OS (2 biological replicates each) |
| Fragments | 6,552,445 deposited; 5,803,220 pass the input filter |

A G-quadruplex needs four runs of guanines on **one** strand, so it is an
intrinsically strand-asymmetric structure. During transcription the two strands do
different jobs: the template strand is read by the polymerase, and the
non-template strand is displaced as single-stranded DNA, where it is free to fold.
A G4 on the template strand is therefore an obstacle in the polymerase's path,
while a G4 on the non-template strand can form behind it. Those are different
predictions, and an MPRA that tiles every human promoter with hundreds of
overlapping fragments is an unusually direct way to test them.

### Two strand frames, and why the distinction is not pedantic

"Template strand" is defined relative to a direction of transcription, and in an
MPRA there are two candidates:

- **reporter frame** — transcription in the assay runs along the fragment's
  **cloned orientation**. This is the frame the measured activity can respond to.
  **Primary.**
- **promoter frame** — transcription in the native locus runs along the promoter's
  strand. Speaks to the endogenous gene. **Secondary.**

The library clones fragments in both orientations (measured: 50.0% each), so the
two frames disagree for about half of all fragment–promoter assignments. An
analysis in the promoter frame alone averages the causal effect with its own mirror
image and dilutes it toward zero. Both are computed and reported side by side; see
the header of `scripts/20_annotate_fragments.R`.

## What the workflow does

```mermaid
flowchart TD
    subgraph inputs["Public input data"]
        CT[("GSE301246<br/>MH4 raw barcode counts<br/>hg19")]
        TSS[("Authors' TSS selection<br/>30,607 promoter windows")]
    end
    CT --> A["<b>Stage A</b> — normalisation and activity<br/><i>scripts 00-06</i>"]
    TSS --> A
    A --> B["<b>Stage B</b> — sequences and GC background<br/><i>scripts 10-11</i>"]
    B --> C["<b>Stage C</b> — G4 calling, per strand<br/><i>scripts 12-14</i>"]
    C --> D["<b>Stage D</b> — predicted folding<br/><i>scripts 15-18c</i>"]
    C --> E["<b>Stage E</b> — fragment annotation<br/><i>script 20</i>"]
    A --> E
    E --> F["<b>Stage F</b> — within-promoter statistics<br/><i>scripts 21-26</i>"]
    D --> F
    E --> G["<b>Stage G</b> — cloned-orientation test<br/><i>script 27</i>"]
    E --> H["<b>Stage H</b> — permutation nulls<br/><i>script 28</i>"]
    F --> OUT[("results/tables/<br/>results/figures/")]
    G --> OUT
    H --> OUT
```

| Stage | Scripts | What happens | Figure themes |
|---|---|---|---|
| **A** | 00–06 | Manifest and byte-verified download; column discovery; RPM → ratio → log2 activity per fragment, mirroring the authors' `normalize_counts.py`; promoter windows; promoter activity as the mean of its fragments; the replicate-correlation positive control | `01_qc`, `02_activity` |
| **B** | 10–11 | Genomic-forward sequence for the merged extents of the assigned fragments — 32 Mbp instead of the 1,506 Mbp that per-fragment extraction would rescan; GC-matched **and** unmatched background windows | `01_qc`, `04_folding` |
| **C** | 12–14 | pqsfinder run separately on `+` and `-`; overlapping registers collapsed score-first; signed sliding-window G4Hunter with a threshold calibrated to a stated FPR | `03_g4_calls` |
| **D** | 15–18c | DeepG4 on an explicit 201 bp tiling *and* on PQS-centred windows, with a measured tiling-step sensitivity check; G4ShapePredictor topology; the two AUROCs that separate "detects G4s" from "detects GC"; the precision sweep and the literature-control benchmark | `04_folding`, `08_topology` |
| **E** | 20 | Fragment × G4 overlap requiring full containment; the two strand frames; GC content; the covariates | `06_fragment_effects` |
| **F** | 21–26 | Within-promoter paired tests, the `(1 \| promoter_id)` mixed model, per-promoter effect sizes, the template-vs-non-template headline test in both frames, GAM dose response, topology strata, the predicted-folding interaction, and cross-cell replication | `06_fragment_effects`, `07_strand`, `08_topology`, `04_folding`, `10_replication` |
| **G** | 27 | Intervals the library contains in **both** cloned orientations: the same DNA transcribed both ways, so a G4 is template in one copy and non-template in the other with sequence, GC, length and promoter held exactly constant | `11_orientation` |
| **H** | 28 | The nulls that make a negative result possible: strand-swap, within-promoter label permutation, shuffled G4 status, and the C-rich comparison arm | `12_controls` |

One rule per numbered script, all wired into a single `rule all` — 27 rules, see
[`Snakefile`](Snakefile).

## Repository layout

```
G4_PARM_libraries_pipeline/
├── Snakefile                      # one file, no wildcards, dumps config.effective.yaml
├── config/
│   ├── config.yaml                # the only tunable surface
│   └── config.local.example.yaml  # point at data you already have (git-ignored twin)
├── data/
│   ├── geo_manifest.tsv           # acquisition registry: url + exact bytes + provenance note
│   ├── known_g4_controls.tsv      # 10 literature G4s with NMR/X-ray topology
│   ├── raw/  reference/           ← downloaded (git-ignored, ~230 MB)
├── envs/                          # install_r_packages.R + 3 conda YAMLs (pins are load-bearing)
├── scripts/
│   ├── _shared/helpers.R          # the only library: config, genome, G4Hunter, plotting, gates
│   └── NN_*.R / NN_*.sh           # one numbered script per rule
├── verify/                        # reasoning checks; no cache, no genome, ~1 min
├── docs/decisions/                # evidence records for the judgement calls
└── results/  cache/  logs/        # generated
```

**Committed vs generated:** the repository tracks the workflow, the curated G4
control table, the GEO manifest and the small summary tables. Inputs, caches,
logs, the full figure set and the large per-fragment tables are reproduced by
running the pipeline. `.gitignore` states the rule and enforces it with an explicit
allow-list.

## Data availability

All input data are public. Nothing in this repository needs restricted access.

| Dataset | Accession | What it provides |
|---|---|---|
| PARM MPRA, library MH4 | [GSE301246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301246) | raw barcode counts: `iPCR`, two `pDNA` transfections, and 2 replicates × 7 cell lines + treatment arms |
| Authors' TSS selection | [PARM_preprocessing_pipeline](https://github.com/vansteensellab/PARM_preprocessing_pipeline) | 30,607 promoter + 29,297 EnhA windows, hg19 |

Source study: Klaassen *et al.*, "Plasticity of regulatory grammar in human
promoters uncovered by MPRA-trained deep learning" (PMID 41639451). **Please cite
it whenever you use these data.**

### The count columns, and what they mean

```
chr  start  end  strand  iPCR  pDNA_MH04_T1  pDNA_MH04_T2  <CELL>_B1  <CELL>_B2  …  pDNA_T1_T2_sum
```

`strand` is the **cloned orientation** of the fragment in the reporter, not a
coordinate detail — it is what makes the reporter frame computable. `iPCR` counts
come from inverse-PCR barcode-to-fragment association, so it is a
molecule-**complexity** measure with a minimum of 1 by construction; `pDNA` is
library **abundance**. They are not interchangeable and both enter every model. See
`docs/decisions/normalization-denominator.md`.

The file also contains LNCaP, HCT116, MCF7 and HEK293, and the heat-shock, PMA and
Nutlin-3a arms with their matched controls. All are deliberately **out of scope**:
no rule reads them.

### Downloading

```bash
# Linux / macOS / WSL
bash scripts/01_download_data.sh                  # the count table only
bash scripts/01_download_data.sh --refs           # + reference annotation + G4SP clone
bash scripts/01_download_data.sh --dry-run        # show the plan, download nothing
```

```powershell
# Windows PowerShell, from the repository root
.\scripts\01_download_data.ps1
.\scripts\01_download_data.ps1 -Refs
.\scripts\01_download_data.ps1 -WhatIf
```

**Already have the data?** Don't copy it. Point the workflow at it with a local
overlay — `--configfile` merges recursively, so you only list the paths you change:

```bash
cp config/config.local.example.yaml config/config.local.yaml   # then edit the paths
snakemake --cores 4 --configfile config/config.local.yaml
```

(`config/config.local.yaml` is git-ignored. Plain `--config paths.raw_dir=…` does
*not* work: `--config` only reaches top-level keys, hence the overlay file.)

## Installation

Two routes, kept in step. On **native Windows** use the R installer — bioconda has
no Windows builds of the Bioconductor genomics stack, so conda cannot provide it:

```bash
Rscript envs/install_r_packages.R              # install what is missing
Rscript envs/install_r_packages.R --check      # report only; exits 1 if anything is missing
```

On **Linux / macOS / WSL** you may prefer `conda env create -f envs/r_g4_hg19.yaml`.

Two pinned python environments exist and their pins are **load-bearing**:
`envs/g4sp.yaml` pins scikit-learn 1.0.2 because the shipped G4ShapePredictor
pickles cannot be unpickled by 1.3+; `envs/tf_new.yaml` pins TensorFlow 2.13 /
Keras 2 because Keras 3 broke DeepG4's `predict` dispatch. Read the comments in
those files before changing them.

## Running the workflow

```bash
conda activate G4
bash verify/run_all.sh           # 45 assertions, ~1 min, no heavy inputs
snakemake -n                     # dry run — always start here
snakemake --cores 4              # resume: skips rules whose outputs are current
snakemake --cores 4 --forceall   # from scratch, ignoring every existing output
snakemake --cores 4 scan_pqs     # a single rule, by name
snakemake --cores 4 --forcerun scan_pqs   # after changing a threshold
```

Run **without** `--use-conda`. R is system R; the three G4ShapePredictor rules shell
out through `conda run -n g4sp` themselves, and `deepg4_predict` reaches TensorFlow
through reticulate → `tf-new`. Both env names are config values.

### Resources

Full `--forceall` run: **≈ 1 h 10 m** at `--cores 4`, peak memory a few GB.

| Rule | Wall clock | Notes |
|---|---|---|
| `normalize_activity` | ~3 min | 6.5 M rows, `data.table` throughout |
| `promoter_activity` | ~4 min | 5.15 M fragment–promoter pairs |
| `extract_sequences` | ~2 min | 32 Mbp extracted |
| `scan_pqs` | **~15 min** | 32 Mbp × 2 strands; the longest single rule |
| `g4hunter` | ~5 min | per-base scores computed once per region |
| `gc_background` | ~3 min | two arms × 50,000 windows, N-free, excluding the scanned regions |
| `deepg4_predict` | **~11 min** | ~321 k tiles + ~112 k PQS windows + 100 k background, batched through Keras on CPU, plus the step-sensitivity rescan |
| `preflight` | ~2 s | proves the R interpreter before anything else runs |
| `g4sp_topology` | ~1 min | one `predict_proba` over the whole catalogue |
| `control_benchmark` | seconds | 10 sequences; run it first if you want the topology verdict early |
| `fragment_effects` / `strand_effects` | ~5 min each | mixed models on a seeded stratified subsample |
| `dose_response` | ~4 min | four GAMs per cell line on a seeded subsample |
| `negative_controls` | ~8 min | 100 permutations × 4 nulls × 3 cell lines |

`scan_pqs` writes ~108,000 lines of scanner chatter to stdout that R cannot
suppress; everything the rule says itself goes to stderr, so
`grep -v "Search status" logs/12_scan_pqs.log` leaves the real content.

**Reading a finished run in the right order.** The gates come before the results:
`session_info.txt` (which R ran?) → `activity_qc_metrics.csv` (is the normalisation
right?) → `g4sp_calibration_metrics.csv` and `deepg4_sanity_metrics.csv` (are the G4
tools calibrated, and how much of DeepG4's discrimination is GC alone?) →
`negative_control_tests.csv` (does the design manufacture its own answer?) → only
then `fragment_effects_lmm.csv`, `strand_effects_lmm.csv`, `orientation_tests.csv`
and `cross_cell_replication_tests.csv`.

**Smoke test.** Set `promoter_subsample: 500` for a fast end-to-end pass, then back
to `null`. Sequence and PQS caches are keyed on promoter count, so a smoke run
cannot contaminate the full cache.

## Configuration

`config/config.yaml` is the only tunable surface; the scripts read nothing from the
environment. Every non-obvious default carries an inline comment with its measured
justification and how to revert. Keys worth knowing:

| Key | Default | Why |
|---|---|---|
| `normalization.column` | `pDNA_T1_T2_sum` | see `docs/decisions/normalization-denominator.md`; a `>= 10` filter on `iPCR` would discard 75% of the library |
| `promoters.source` | `authors` | reproduces the published 30,607 exactly; `reconstruct` does not |
| `pqsfinder.strands` | `["+", "-"]` | never `"*"` — that merges the strands and makes the whole question unanswerable |
| `annotation.min_coverage_fraction` | `1.0` | a G4 cut by a fragment boundary cannot fold |
| `g4hunter.threshold` | `null` | calibrate to a stated FPR; do not paste a literature cutoff |
| `g4sp.backfill_abstentions` | `false` | **never** set true; see Limitations |

The Snakefile dumps the merged config to `config/config.effective.yaml` on every
invocation and hands every rule that path. Read it when you need to know what the
scripts actually saw.

## Outputs

`results/tables/` is flat: `*_metrics.csv` are two- or three-column
`metric`/`value`/`note` summaries, `*_tests.csv` carry one row per statistical test
with **an effect size beside every p-value**, and `*.tsv.gz` are the large
per-fragment tables. `results/figures/NN_theme/` holds every figure twice, as a
cairo PDF and a 300 dpi PNG.

Start with `promoter_annotation_metrics.csv`, `activity_qc_metrics.csv` and
`fragment_annotation_metrics.csv` — between them they say whether the run is
trustworthy before any biology is read.

## Limitations

Stated plainly, because several of these bound what can be concluded.

**MPRA fragments are episomal.** They sit on a plasmid with different topology,
supercoiling and chromatin from the native locus, so G4 formation in the reporter
need not mirror the genome. This workflow measures whether **G4-forming sequence**
affects **autonomous promoter activity**. It cannot by itself establish that a G4
folds in vivo at that promoter.

**GC content is the dominant confounder and it is not fully separable.**
G4-forming sequence is GC-rich, and GC content independently predicts promoter
activity. GC is a covariate in every model, but adjustment is not the same as
control, and an over-aggressive GC-matched background can remove the signal along
with the confounder. Read the adjusted and unadjusted estimates together.

**Basal activity only.** No treatment contrast is in scope, so cross-cell-line
replication carries the whole burden of demonstrating an effect is real. The
deposited heat-shock, PMA and Nutlin-3a arms are available for a future differential
layer.

**Only 80.1% of library fragments are analysed** — the rest fall outside every
promoter window (0.2% in EnhA regions, 19.7% off-target capture). The EnhA panel
was the obvious explanation for the shortfall and measurement showed it is not.

**Our activity values are not the study's.** We re-derive from raw counts, and the
denominator had to be inferred. Promoter-level replicate Pearson reproduces the
published > 0.9, which is reassuring, but the numbers are ours.

**Power cuts both ways.** With millions of fragments almost any effect reaches
p ≈ 0. Read the effect sizes, not the stars.

**A G4 caller is not a G4.** pqsfinder reports *potential*. DeepG4's discrimination
against GC-matched background was weak (AUROC 0.591) in the sibling pipeline, so it
is a soft ranking signal here, never binary truth. Rule 17 measures it again on this
data, in-species, against **both** a matched and an unmatched background, because
the matched figure alone cannot distinguish "the predictor is mostly a GC detector"
from "the matching removed the signal".

**v1 measures sequence potential, never observed folding.** This release uses no
experimental G4 map at all — pqsfinder, G4Hunter and DeepG4 are all sequence
models. So the strongest statement available here is that a G4 *could* form in a
fragment and that activity tracks that propensity; nothing in these outputs shows
that a G4 *did* fold anywhere. Rule 25's interaction term asks whether the effect
concentrates in motifs DeepG4 scores highly, which is a second sequence model's
opinion rather than evidence — and DeepG4 and pqsfinder can share a bias. BG4
CUT&Tag (GSE181373), G4-seq (GSE63874) and Chem-map (GSE209713) are deliberately
deferred to a later version; when they arrive they will be manifest rows fetched by
`01_download_data.sh --refs`, not reads from another repository. One asymmetry to
anticipate: BG4 data exist for K562 and U2OS but not HepG2, so that layer will be
cell-matched for two of the three lines and must be reported per line rather than
pooled.

**The orientation test may not have the power its design deserves.** Only 5,952
genomic intervals appear in the library in both cloned orientations, and requiring
a single-strand G4 as well cuts that further. `orientation.min_pairs` drops the test
outright below 200 usable pairs rather than reporting it weakly — a design this
clean invites more weight than a small *n* can carry, and an underpowered null
would be read as evidence of no strand effect when it is evidence of nothing.

**Never back-fill classifier abstentions.** In the sibling pipeline v1.0, G4ShapePredictor's
`mixed` calls were replaced by a loop-length heuristic; that heuristic supplied
~85% of the "hybrid" and ~70% of the "antiparallel" stratum while agreeing with
G4ShapePredictor at Cohen's κ = −0.0098, i.e. worse than chance. `mixed` is a
stratum here and stays one. `g4sp.backfill_abstentions: false` is not a tuning
knob.

## Selected results

*No biological claim is made here yet.* All 27 rules exist and the DAG is complete,
but the G4 stages have been executed only far enough to confirm they work. This
section will carry measured numbers with the artefact that proves each one, and it
will state the null results as prominently as any positive one — a flat result on a
headline test is a finding, not an embarrassment.

What is measured so far:

| Claim | Value | Artefact |
|---|---|---|
| Promoter-level replicate Pearson (study reports > 0.9) | HepG2 0.987, K562 0.995, U2OS 0.943 | `activity_qc_metrics.csv` |
| Promoter set reproduces the published count | 30,607 (+0.00%) | `promoter_annotation_metrics.csv` |
| Fragments per promoter window | median 194, max 1,884 | `promoter_activity_metrics.csv` |
| PQS called, both strands | 111,964 raw; 50.24% plus strand | `pqs_scan_metrics.csv` |
| Literature G4Hunter cutoff 1.2 on 400 bp windows | 30% false-positive rate | `verify/test_g4hunter.R` |
| G4ShapePredictor on literature controls (gate: ≥ 8/10) | **8/10** — c-MYC, c-KIT1/2, VEGF, KRAS parallel; TBA antiparallel; human telomere hybrid. Misses HRAS and BCL2, both structurally polymorphic | `g4sp_control_benchmark.csv` |
| DeepG4 responds to sequence, not a constant | Pu27 in neutral flank 0.991 vs GC-matched random 0.259 | `deepg4_metrics.csv` |
| Intervals available for the orientation test | 5,952 present in both cloned orientations | `schema_metrics.csv` |

## Reproducibility notes

- Every stochastic step is seeded from config, so tables are byte-reproducible.
- Cache filenames encode the parameters that determine their contents
  (`pqs_raw_n26887_ms47.rds`), so changing a threshold forces a rebuild instead of
  silently reusing a stale artefact, and a smoke run cannot contaminate a full one.
- `config/config.yaml` is deliberately **not** a declared rule input: it is
  regenerated into `config.effective.yaml` every invocation and declaring it would
  rerun the whole DAG on a comment edit. Use `--forcerun <rule>` after changing a
  threshold.
- `bash verify/run_all.sh` re-derives the load-bearing claims without the heavy
  inputs and **exits non-zero on failure**.
- `sessionInfo()` from any run records the exact package versions used.

## Citation

If you use this workflow, cite it using [`CITATION.cff`](CITATION.cff), and cite the
source MPRA study (Klaassen *et al.*, GSE301246) whose data it analyses. Third-party
tools each keep their own citation — see [`THIRD_PARTY.md`](THIRD_PARTY.md).

## License

Code is MIT ([`LICENSE`](LICENSE)). Derived data products are CC-BY-4.0 with dual
attribution to this repository and to the source study
([`LICENSE-DATA.md`](LICENSE-DATA.md)). Third-party software and reference data are
not redistributed here and carry their own terms
([`THIRD_PARTY.md`](THIRD_PARTY.md)).

## Acknowledgements

The MPRA data are the work of Klaassen *et al.* in the van Steensel lab, and the
promoter annotation and the normalisation this workflow mirrors come from their
`PARM_preprocessing_pipeline`. The read-level meaning of the `iPCR`, `pDNA` and
`strand` columns is documented by their `SuRE-variants-pipeline`. The workflow
conventions, QA discipline and audit culture are carried over from
`G4_Promoter_Pipeline` and `G4_CnT_TFBS_Overlap`.
