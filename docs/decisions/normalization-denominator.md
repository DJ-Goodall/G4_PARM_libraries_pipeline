# Decision: the normalisation denominator is the pDNA sum, not iPCR

**Status:** decided. `normalization.column: pDNA_T1_T2_sum` in `config/config.yaml`.
**Asserted by:** `verify/test_normalization.R`.
**Both arms are computed** and compared in `results/tables/normalization_arm_comparison.csv`,
so the choice is auditable rather than asserted.

## The question

The source study's Methods state the ratio as

```
ratio(fragment, replicate) = cDNA_RPM / iPCR_RPM + Q01(ratio_replicate)
```

which reads as an unambiguous instruction to divide by iPCR. But the authors' own
implementation takes the denominator as a parameter, and their committed
configuration for the sibling library sets it to a **pDNA** column. Only one of
these can describe what was actually done, and every activity value in this
workflow depends on which.

## The evidence

**1. The implementation makes it a parameter, and the shipped config chooses pDNA.**
`vansteensellab/PARM_preprocessing_pipeline/scripts/normalize_counts.py` takes
`norm_col` (default `"iPCR"`), but the committed `example_config.yaml` for the
pHY3 library sets `NORMALIZATION_COLUMN: pDNA_pHY3_T2` with
`NORMALIZATION_THRESHOLD: 10`.

**2. The paper's own exclusion criterion is stated in pDNA.**
The Reporting Summary gives the data exclusion as "fragments with a **pDNA** count
of >= 10" — not an iPCR count.

**3. Decisively, the counts themselves make the iPCR reading impossible.**
Measured on the deposited MH4 table (`results/tables/input_column_summary.csv`):

| column | median | fraction >= 10 |
|---|---|---|
| `iPCR` | 6 | 0.254 |
| `pDNA_MH04_T1` | 33 | 0.821 |
| `pDNA_MH04_T2` | 34 | 0.824 |
| `pDNA_T1_T2_sum` | 67 | **0.886** |

A `>= 10` filter on `iPCR` would discard **75% of the library**. The same filter
on `pDNA_T1_T2_sum` retains **89%**. A published exclusion criterion that throws
away three quarters of the data without comment is not a plausible reading; the
pDNA one is.

**4. `pDNA_T1_T2_sum` is a precomputed convenience column, which is what you
create when a column is destined to be the denominator.** It equals
`pDNA_MH04_T1 + pDNA_MH04_T2` in **100.0000%** of the 6,552,445 rows — asserted in
`verify/test_normalization.R` and checked on every run by `02_probe_schema.R`.

## What the two arms actually give

Both arms are run. Measured (`normalization_arm_comparison.csv`), comparing
fragment activity from the two denominators on the 5,803,220 fragments both retain:

| cell line | Pearson | Spearman | median difference |
|---|---|---|---|
| HepG2 | 0.939 | 0.957 | +0.029 |
| K562 | 0.926 | 0.902 | +0.141 |
| U2OS | 0.914 | 0.943 | +0.014 |

So the choice matters but does not overturn anything: the two denominators agree
at ρ = 0.90–0.96. Any result that depended on the difference between them would be
too fragile to report, and the comparison table is the place to check that.

## Why iPCR is the wrong denominator in principle, not just in practice

The two columns measure different things, and the sibling read-processing pipeline
(`vansteensellab/SuRE-variants-pipeline`) makes this explicit. `iPCR` counts come
from inverse-PCR read pairs that **associate a 20 nt barcode with a genomic
fragment**; a fragment appears in the table at all only because iPCR found it, so
`iPCR` is a barcode/molecule-**complexity** measure and its minimum is 1 by
construction (measured: zero fragments have `iPCR == 0`). `pDNA` counts are
plasmid-input barcode counts, i.e. library **abundance** — the quantity a cDNA
count has to be normalised against.

Both are retained as covariates in every model in Stage F for exactly this reason:
they are not interchangeable, and adjusting for abundance is not the same as
adjusting for complexity.

## What would change this decision

Direct confirmation from the authors, or a statement in supplementary material
naming the column. Until then the arms comparison stands as the audit trail. To
switch, set `normalization.column: iPCR` and `normalization.threshold: 1` — but
note that `>= 10` on iPCR is not a usable filter, so the published exclusion
criterion cannot be reproduced in that arm.
