# Decision: use the authors' own TSS selection, not a reconstruction

**Status:** decided. `promoters.source: "authors"` in `config/config.yaml`.
**Asserted by:** `verify/test_promoter_geometry.R`.
**Result:** exactly **30,607** promoter windows — the published count, to the row.

## The question

The count table carries fragment coordinates only, no promoter annotation, so the
promoter set has to come from somewhere. The plan was to reproduce the study's
selection from its Methods description: GENCODE TSSs additionally required to be
"active in at least one cell type or tissue according to the FANTOM5 database",
reported as yielding 30,607 TSSs.

## What the reconstruction gave, and why it was abandoned as the primary route

Reconstructing from GENCODE v19 (GRCh37) plus the FANTOM5 robust phase1+2 CAGE
peak set, requiring a same-strand CAGE peak within 500 bp:

| step | TSSs remaining |
|---|---|
| GENCODE v19 transcripts | 196,520 |
| gene_type in {protein_coding, lincRNA, antisense, processed_transcript} | 168,384 |
| on standard chromosomes | 168,371 |
| unique TSS positions | 151,267 |
| FANTOM5 CAGE peak within 500 bp, same strand | **92,544** |

92,544 against a published 30,607 — a factor of three. The initial reading was
that the study's filter must be more stringent than the Methods sentence implies.
**That reading was wrong**, and the transcript-ID cross-check is what showed it.

## The cross-check that settled it

The authors' window names carry the transcript they were derived from
(`0_MTATP8P1_ENST00000467115.1`), so the two sets can be compared by **identifier**
rather than by position. That separates two very different explanations:

- **only 36.4%** of the authors' transcript IDs exist in GENCODE v19 at all
  → they used a **different GENCODE release**, so the reconstruction is not a
  reconstruction of their selection and its size says nothing about their
  stringency;
- for the **11,143 transcripts present in both sets**, our window geometry places
  the TSS exactly where GENCODE does in **100.00%** of cases
  → the window arithmetic is right, which is a genuine regression test and it
  passes.

A positional overlap test cannot distinguish these two; it gave an
uninterpretable "50% recovered". The identifier test is why the cross-check is
worth keeping at all.

## The authoritative source

`vansteensellab/PARM_preprocessing_pipeline` commits the selection itself, as one
BED per chromosome under
`example_data/regulatory_features/tss_selection_m300_p100/`. Despite living under
`example_data/`, it is the full set:

- **30,607** rows prefixed `0_` (promoters) — the published count exactly
- **29,297** rows prefixed `1_` (`EnhA` enhancer regions)
- every promoter window **401 bp**, stranded (15,568 `+` / 15,039 `-`)
- names are `0_<GENE>_<TRANSCRIPT>`, i.e. the study's own `FEAT` identifiers, so
  cross-referencing published promoter-level results is a string match

**Confirmed hg19** by the only test that matters here — agreement with the data:
99.4% of these windows contain at least one MPRA fragment, with a median of 194
fragments per window. A build mismatch could not produce that.

These 23 files are fetched by `scripts/01_download_data.sh --refs` and are rows in
`data/geo_manifest.tsv` like any other input.

## Consequences worth stating

**Fragment coverage.** 80.1% of library fragments fall inside a promoter window,
0.2% inside an `EnhA` region and 19.7% inside neither. The EnhA panel was the
obvious explanation for the shortfall and it is **not** the explanation — the bulk
is off-target hybridisation capture, expected for a capture library. Only the 80.1%
are analysed. This was a pre-run prediction that the measurement contradicted, and
it is corrected here rather than left standing.

**The enhancer regions are carried through** (`results/tables/enhancer_windows.tsv.gz`)
but are not analysed. They are a ready-made second substrate if the promoter
analysis produces something worth testing at enhancers.

**A bug this decision surfaced.** Chasing the reconstruction discrepancy exposed a
real error in an earlier draft: the TSS was placed with `end - downstream` on both
strands, which is the plus-strand formula. On the minus strand that misplaces the
TSS by exactly `upstream - downstream` = 200 bp, and would have corrupted
`position_relative_to_tss` for 15,039 of 30,607 promoters — silently, with no
error and no implausible output. The correct form is: the TSS sits `upstream` bases
in from the window's 5' end, where the 5' end is `start` on `+` and `end` on `-`.
`verify/test_promoter_geometry.R` asserts this on synthetic windows of both
strands, confirms the buggy formula is off by exactly 200 bp so the test has teeth,
and re-checks all 30,607 real windows.

## The fallback

`promoters.source: "reconstruct"` still works and `promoters.gencode_only_fallback`
drops the FANTOM5 requirement. Both are documented escape hatches, not
alternatives of equal standing: neither reproduces the published promoter set, and
using either makes every promoter-level comparison with the published work
approximate. Say so in the README if you switch.
