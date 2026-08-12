# Licence for the data products in this repository

The MIT terms in [`LICENSE`](LICENSE) cover the **workflow code**: the `Snakefile`,
`config/`, `scripts/`, `envs/`, `verify/` and the documentation.

The **derived data products** distributed alongside the code are released under the
**Creative Commons Attribution 4.0 International** licence
([CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/)):

- `results/tables/*.csv`, `results/tables/*.tsv` — the small summary tables
  committed with a release
- `docs/figures/*.png` — the showcase figures reproduced in the README
- `data/geo_manifest.tsv` — the acquisition manifest for the input file
- `data/known_g4_controls.tsv` — the hand-curated set of literature-validated
  G-quadruplex topologies (the underlying structural determinations belong to the
  primary publications cited in its `note` column)

You may share and adapt these with attribution to this repository **and** to the
source study (Klaassen *et al.*, "Plasticity of regulatory grammar in human
promoters uncovered by MPRA-trained deep learning", PMID 41639451, GEO GSE301246).

**Not covered here.** Third-party software invoked by this workflow (pqsfinder,
DeepG4, G4ShapePredictor, the Bioconductor stack) and third-party reference data
(GENCODE, FANTOM5, UCSC, G4-seq, BG4 CUT&Tag / Chem-map) are neither included nor
redistributed in this repository and carry their own licences — see
[`THIRD_PARTY.md`](THIRD_PARTY.md). The input MPRA count table remains under the
terms of its GEO deposition.
