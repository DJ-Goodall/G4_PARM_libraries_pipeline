# Changelog

All notable changes to this workflow are recorded here. Versions follow
[semantic versioning](https://semver.org/): the major version changes when the
scientific output changes, the minor version when rules or parameters are added,
and the patch version for documentation and fixes that leave results unchanged.

## [Unreleased] — targeting 0.1.0

First implementation. All 27 rules exist and the DAG is complete (28 jobs from
scratch, including the preflight gate), but the workflow has not yet been run end to
end, so this entry records what was **built**
plus the handful of numbers that have actually been measured. Any further
quantitative claim added here must come from a run and be re-derivable by
[`verify/run_all.sh`](verify/).

**Measured so far** (each with the artefact that produced it):

- Promoter-level replicate Pearson **0.987 / 0.995 / 0.943** for HepG2 / K562 /
  U2OS, against the source study's stated > 0.9 — the positive control for the
  whole normalisation (`activity_qc_metrics.csv`).
- Promoter set reproduces the published **30,607** windows exactly, using the
  authors' own committed TSS selection (`promoter_annotation_metrics.csv`).
- **111,964** PQS called, 50.24% on the plus strand, every coordinate verified
  against the genome (`pqs_scan_metrics.csv`).
- G4ShapePredictor reproduces **8 of 10** literature controls at
  `g4sp.precision: 0.80`, matching the upstream benchmark and clearing the
  `min_controls_correct` gate. The two misses (HRAS, BCL2) are both structurally
  polymorphic (`g4sp_control_benchmark.csv`).
- DeepG4 responds to sequence rather than returning a constant: cMYC Pu27 in a
  neutral flank scores **0.991** against **0.259** for GC-matched random sequence
  — the regression check for the `predictions[[1]]` defect described below.
- **45 assertions** in `verify/` pass, including the orientation algebra and the
  exactness of the strand-swap null.

### Added

- **The whole workflow.** One `Snakefile` over numbered scripts in `scripts/`,
  covering: acquisition and normalisation of the PARM MH4 raw count table
  (Stage A), sequence extraction and GC-matched backgrounds (Stage B),
  strand-resolved G-quadruplex calling with pqsfinder and a signed G4Hunter
  statistic (Stage C), predicted folding from DeepG4 and topology from
  G4ShapePredictor with its literature-control benchmark (Stage D), fragment
  annotation (Stage E), the
  within-promoter statistics (Stage F), the cloned-orientation test (Stage G) and
  the negative controls (Stage H).
- **`normalization_column` as a first-class config choice** with both arms run.
  The source paper's Methods write the ratio as `cDNA_RPM / iPCR_RPM`, but the
  authors' own `normalize_counts.py` takes the denominator as a parameter, their
  committed pHY3 config sets it to a pDNA column, the Reporting Summary states
  exclusions in terms of pDNA, and the `>= 10` threshold is unusable on the
  `iPCR` column (values of 1–15 per fragment). Default is
  `pDNA_T1_T2_sum`; `iPCR` runs alongside and
  `results/tables/normalization_arm_comparison.csv` reports the comparison.
  Reasoning recorded in
  [`docs/decisions/normalization-denominator.md`](docs/decisions/normalization-denominator.md).
- **Cloned-orientation test** (`27_orientation_test.R`). Where the same genomic
  interval appears in the library on both strands, the same sequence carries its
  G-quadruplex on the template strand in one copy and the non-template strand in
  the other, with promoter identity, GC content, fragment length and library
  abundance held exactly constant. `02_probe_schema.R` counts the available pairs
  up front so the analysis is either justified or explicitly dropped.
- **Two permutation nulls** (`28_negative_controls.R`): a strand-swap null that
  shuffles `motif_strand` within promoter, and a fragment-label permutation null
  that shuffles activity within promoter and targets the `(1 | promoter_id)`
  design directly. Both must return a null effect.
- `verify/run_all.sh` — a standalone harness that needs neither the count table
  nor the cache, asserts each load-bearing claim with `stopifnot()`, and exits
  non-zero on any failure.
- **A `preflight` rule and `paths.rscript`.** Every R rule now runs through one
  explicitly configured interpreter, and the DAG's R roots depend on a gate that
  records which R was used — path, version, `R_LIBS_USER`, every `.libPaths()`
  entry — and refuses to start if that R cannot load the package set. Written to
  `results/tables/session_info.txt`. See *Fixed* below for what this prevents.
- **A measured tiling-step sensitivity check** in `15_deepg4_predict.R`: a seeded
  subsample of regions is rescanned at `deepg4.step_check_step` and the per-fragment
  maxima compared, reporting Pearson, Spearman, median absolute difference and the
  fraction of calls that flip across `probability_threshold` — the quantity that
  would actually change a stratum downstream.

### Fixed — relative to the pipelines this one inherits from

- **DeepG4 output is parsed by the returned object, not reconstructed.**
  `G4_mpra_pipeline` called `DeepG4Scan()`, took `predictions[[1]]`, and rebuilt
  window positions with `seq(1, by = step_size, ...)`. The committed result was
  every score exactly `1` across 14,037 rows, coordinates that did not
  correspond to the scored windows, and errors on ~82 % of promoters. Script
  `15` uses `DeepG4::DeepG4()` on a tiling we generate ourselves, replicates
  DeepG4's internal N-frequency row drop so identifiers stay aligned, and
  `stop()`s if the prediction vector length does not match the input.
- **Minus-strand G-quadruplex coordinates.** `G4_mpra_pipeline` extracted
  sequence strand-aware (so minus-strand promoters were reverse-complemented)
  while computing `motif_start_genomic = feat_start + motif_start - 1`, which
  assumes forward orientation — mirroring every minus-strand coordinate and
  inverting the template/non-template call. Script `10` extracts genomic-forward
  sequence with a strand-`*` range; strand is always an explicit column.
- **`findOverlaps` is called with `ignore.strand = TRUE` everywhere.** In
  `G4_Promoter_Pipeline` v1.0 a stranded range was passed to a strand-aware
  `findOverlaps`, making `gene_strand == g4_strand` true by construction: every
  row read 100 %, `p = 4.7e-243`, and half the peaks were silently dropped.
  Script `20` keeps overlap detection strand-agnostic and carries the
  quadruplex's strand as data, with a degenerate-table detector for that exact
  pathology.
- **G4Hunter uses a signed sliding-window maximum, not a window mean.** The
  window mean dilutes a ~25 nt motif across a 200–600 bp fragment; measured
  correlation with pqsfinder was 0.635 for the maximum against 0.0004 for the
  mean. The threshold is calibrated to a stated false-positive rate against
  random length-matched hg19 windows rather than taking a literature value.
- **No classifier abstention is ever back-filled.** `G4_Promoter_Pipeline` v1.0
  replaced G4ShapePredictor's `mixed` calls with a loop-length heuristic, which
  supplied most of the hybrid and antiparallel strata while agreeing with
  G4ShapePredictor at κ = −0.0098 — worse than chance. Here `mixed` is a stratum
  and stays one.
- `verify/run_all.sh` propagates failure. The ancestor's harness reported success
  unconditionally.
- **The R interpreter is no longer whichever `Rscript` PATH happens to resolve.**
  A run under an activated conda env failed every check with `there is no package
  called 'Biostrings'` / `'data.table'` / `'ggplot2'`. All three are present in both
  installed R user libraries, so the R that ran saw *neither*: its `.libPaths()` held
  only the ~30 base packages. `Rscript` is not on the Windows PATH at all on that
  machine — it reaches the shell through a profile — so which R ran depended on how
  the shell was started, and all 24 `Rscript scripts/*.R` calls in the `Snakefile`
  had the same exposure. Fixed three ways: `paths.rscript` pins the interpreter, the
  `preflight` rule proves and records it, and `verify/run_all.sh` now *validates*
  each candidate by loading three packages before using it and prints the chosen
  interpreter with its `.libPaths()` in its opening banner.
- **`{RSCRIPT}` is quoted in every rule.** Snakemake shells out through `cmd.exe` on
  Windows, where the usual R location is `C:\Program Files\R\...`; unquoted, that
  splits at the space and cmd reports `'C:/Program' is not recognized as an internal
  or external command`, which looks nothing like a quoting problem.
- **`Rscript -e` is never given a multi-line expression.** Each `-e` is treated as a
  single line of input, so a wrapped expression fails with `unexpected end of input`.
  This silently made every interpreter candidate in an early draft of the `verify`
  probe look unusable.
- **`motif_sequence` is stored on the motif's own strand.** pqsfinder returns
  `PQSViews` over the sequence handed in, so `as.character(pv)` is the
  genomic-forward text on *both* strands — a minus-strand hit came back C-rich,
  the complement of the quadruplex. Coordinates were correct throughout, which is
  why only the sequence-vs-genome gate in rule 12 caught it (49.0% agreement, i.e.
  exactly the plus-strand fraction). Left alone it would have fed C-rich sequence
  to G4ShapePredictor for half the catalogue and produced topology calls with no
  meaning. `scan_pqs_one()` now reverse-complements minus-strand hits, and rule 12
  additionally gates on median G fraction *per strand* — the statistic that
  distinguishes the two conventions, which the coordinate check cannot.
- **`scan_pqs_one()` requires pqsfinder to be attached.** pqsfinder builds its
  result by calling `PQSViews()` unqualified, so `pqsfinder::pqsfinder()` from a
  script that only namespaces it raises `could not find function "PQSViews"` — which
  the function's `tryCatch` converted into an empty result on every sequence. A
  missing `library()` call would have surfaced as "pqsfinder returned no hits" after
  a full-length scan. It now fails immediately and says why.
- **The `verify` interpreter probe no longer passes `--vanilla`.** `--vanilla` implies
  `--no-environ` and `--no-site-file`, so the probe could reject an R whose library is
  reachable only through `Renviron`/`Rprofile.site` — an interpreter the workflow
  itself uses successfully, since the `Snakefile` runs `Rscript script.R` with no
  flags. Observed: the probe declared every candidate unusable inside an activated
  conda env, and `snakemake --cores 4` then ran nine rules through the same `Rscript`.
  The probe now matches the production invocation, prefers `$CONDA_PREFIX`'s R and
  `paths.rscript` over a bare PATH lookup, and prints what each rejected candidate
  actually said instead of discarding it to `/dev/null`.
- **The PQS catalogue names its region column `scan_id`.** `scan_pqs_one()` is a
  generic helper and labels it `seq_id`, while rules 12 and 13 both aggregate
  per-region metrics `by = scan_id` — so rule 12 died with `object 'scan_id' not
  found` at the metrics step, *after* a 20-minute scan and after all the structural
  gates had passed. Renamed once in rule 12, guarded so the existing cache still
  loads (renaming inside the helper would have changed the cached object and cost
  another full scan for a column name). No downstream consumer reads the region id
  at all; only the two metric lines did.
- **Two logical-column row filters that data.table refuses to evaluate.** `DT[flag]`
  and `DT[!flag]` do not filter rows: a bare symbol in `i` is looked up in the
  *calling* scope, and a leading `!` is parsed as not-join syntax and stripped, so
  both raise `'flag' is not found in calling scope, but it is a column of type
  logical`. Rule 23 hit it through `subset = quote(overlaps_g4)` and rule 25 through
  `d[!has_g4, centred]`; both now use the explicit `== TRUE` / `== FALSE` form, which
  is also the optimised one and drops `NA` instead of retaining it. The sibling
  expressions in rules 21 and 28 index plain vectors inside `j` and were never
  affected — this trap only applies to `i`.
- **Grouped medians of integer columns are coerced to double.** `median()` of an
  integer vector returns integer for an odd-sized group and double for an even-sized
  one, and data.table requires one type per column across groups — so rule 23's
  binned arm died on the first even-sized bin (`Column 1 of result for group 4 is
  type 'integer' but expecting type 'double'`) for the two integer predictors,
  `max_pqs_score` and `n_g4`. Rule 5 already guarded against this; rule 23 now does.
- **`geom_errorbarh()` replaced by `geom_errorbar(orientation = "y")`** in rules 22,
  25 and 26. It is deprecated as of ggplot2 4.0.0 and was printing a deprecation
  warning into three logs, which dilutes the soft gates those logs exist to carry.
  Geometry checked identical, dodge included.
- **`pROC` removed from the dependency list.** AUROC is computed from ranks in
  `17_deepg4_sanity.R`, so requiring pROC would have failed the preflight gate for a
  package nothing imports.

### Documentation

- `docs/decisions/` — evidence records in the style of `primetime`'s
  `R1_R2_plan.md`: the question, the test that settled it, and the numbers.
- `THIRD_PARTY.md` names, for every external tool and dataset, the acquisition
  mechanism, its terms, and the numbered script that consumes it.
- `LICENSE-DATA.md` separates code (MIT) from derived products (CC-BY-4.0, dual
  attribution to this repository and to the source study) from third-party
  material (not redistributed) from the input data (GEO deposition terms).

### Not done

- No treatment contrast. The MH4 library was also assayed under heat shock, PMA
  and Nutlin-3a with matched controls, and those columns are present in the input
  file, but they are out of scope here and no rule reads them. Nothing in the
  workflow may require a contrast to produce output — the ancestor's
  control-only mode silently emitted an empty bin-statistics table.
- **No experimental G4 map, by scope decision.** v1 measures G4-forming
  *potential* from sequence — pqsfinder, G4Hunter and DeepG4 are all sequence
  models — and therefore cannot separate "a G4 forms here" from "a G4 could form
  here". BG4 CUT&Tag (GSE181373), G4-seq (GSE63874) and Chem-map (GSE209713), and
  the hg38→hg19 peak liftOver they require, are deferred to a later version. Rule
  25's interaction term asks only whether the effect concentrates in motifs DeepG4
  scores highly, which is a second sequence model's opinion rather than evidence.
  When these datasets are added they will arrive as rows in `data/geo_manifest.tsv`
  fetched by `01_download_data.sh --refs`; nothing in this workflow reads from
  another repository on the same machine, and that is a property worth keeping.
  Anticipated asymmetry for v2: BG4 data exist for K562 and U2OS but not HepG2, so
  the layer must be reported per cell line rather than pooled.
- The promoter annotation defaults to the source study's own committed TSS
  selection, so promoter-level comparison with the published work is exact. The
  GENCODE + FANTOM5 reconstruction is retained as a documented fallback and a
  geometry regression test, not as an equivalent route — see
  `docs/decisions/promoter-annotation.md`.
- DeepG4's tiling step is 100 bp, not the 20 bp originally planned. Motif coverage
  is complete at either (a ~25 nt motif always falls entirely inside some 201 bp
  window below step 176); what a coarser step costs is centredness. Rule 15 now
  measures that directly against a step-20 rescan of a seeded subsample and warns
  if the per-fragment maxima disagree, rather than resting on the argument.
