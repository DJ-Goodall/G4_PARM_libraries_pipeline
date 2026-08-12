# Third-party software and reference data

This workflow orchestrates existing tools and public reference data; none of it is
redistributed in this repository. Everything listed below is fetched by the setup
scripts or by the workflow itself at run time, and each item keeps its own licence
and citation. Please cite the underlying tools alongside this workflow.

## Sequence models (cloned or installed separately)

| Tool | Source | Licence | Role here |
|---|---|---|---|
| G4ShapePredictor | [donn-liew/G4ShapePredictor](https://github.com/donn-liew/G4ShapePredictor) — cloned into `external/` by `scripts/01_download_data.sh --refs` | MIT (© 2023 Donn Liew) | G4 folding topology (parallel / antiparallel / hybrid / mixed) per PQS, in scripts `16`, `18a`, `18b` |
| DeepG4 | [raphaelmourad/DeepG4](https://github.com/raphaelmourad/DeepG4) — installed as an R package with `remotes::install_github()` by `envs/install_r_packages.R` | see upstream repository | CNN probability that a sequence window forms a G4, in script `15` (and its discrimination check in `17`) |

The shipped G4ShapePredictor model pickles were trained with scikit-learn 1.0.2.
The `envs/g4sp.yaml` pins (python 3.9, scikit-learn 1.0.2, numpy < 2) exist because
newer scikit-learn versions cannot unpickle those models — the internal decision-tree
node dtype changed in 1.3. Read the comments in that file before changing them.

DeepG4 requires the Keras 2 `predict` API. `envs/tf_new.yaml` pins python 3.8 /
TensorFlow 2.13.0 / keras 2.13.1 / numpy 1.24.3 for the same reason.

## R / Bioconductor packages

The scientifically load-bearing ones:

| Package | Role | Citation |
|---|---|---|
| `pqsfinder` | primary G4 (putative quadruplex sequence) caller, per strand, script `12` | Hon J, Martínek T, Zendulka J, Lexa M. *Bioinformatics* **33**, 3373–3379 (2017) |
| `BSgenome.Hsapiens.UCSC.hg19` | reference sequence for all sequence extraction (`10`, `11`, `14`) | Bioconductor annotation package |
| `GenomicRanges` / `IRanges` / `Biostrings` | coordinate and sequence algebra throughout | Lawrence M *et al.* *PLoS Comput Biol* **9**, e1003118 (2013) |
| `rtracklayer` | GENCODE GTF and BED I/O (`04`) | Lawrence M, Gentleman R, Carey V. *Bioinformatics* **25**, 1841–1842 (2009) |
| `lme4` / `lmerTest` | within-promoter mixed models, the primary statistic (`21`, `22`, `25`) | Bates D, Mächler M, Bolker B, Walker S. *J Stat Softw* **67**, 1–48 (2015) |
| `mgcv` | GAM smooths for the dose-response panels (`23`) | Wood SN. *J R Stat Soc B* **73**, 3–36 (2011) |
| `data.table` | the count table is millions of rows; `fread`/`fwrite` everywhere | Barrett T *et al.* R package |

Bioconductor packages are released under Artistic-2.0 or similar open licences;
`sessionInfo()` from any run records the exact versions used.

## Reference data (downloaded at run time)

| Resource | Source | Terms | Used by |
|---|---|---|---|
| GENCODE human annotation, GRCh37 (hg19) GTF | [GENCODE](https://www.gencodegenes.org/human/release_19.html) — `scripts/01_download_data.sh --refs` | free for academic and commercial use with attribution | TSS set for the promoter windows (`04`) |
| FANTOM5 human promoter expression | [FANTOM5 / RIKEN](https://fantom.gsc.riken.jp/5/) — `scripts/01_download_data.sh --refs` | FANTOM5 data use policy — cite FANTOM Consortium | activity filter on TSSs, reproducing the source study's selection (`04`) |
| PARM preprocessing pipeline TSS selection | [vansteensellab/PARM_preprocessing_pipeline](https://github.com/vansteensellab/PARM_preprocessing_pipeline) `example_data/regulatory_features/tss_selection_m300_p100/` — `scripts/01_download_data.sh --refs` | as the upstream repository | the authoritative 30,607 promoter windows (`04`); see `docs/decisions/promoter-annotation.md` |

**No experimental G4 map is used in v1.** BG4 CUT&Tag (GSE181373), G4-seq
(GSE63874) and G4 Chem-map (GSE209713) are deliberately out of scope, so this
release measures G4-forming *potential* from sequence and never observed folding.
When they are added, they arrive as manifest rows fetched by
`scripts/01_download_data.sh --refs` — never as reads from another repository on
the same machine.

## Input dataset

The MPRA count table is `GSE301246_PARM_Training_Library_v2_MH4_raw_counts.txt.gz`
from GEO [GSE301246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301246),
deposited with Klaassen *et al.*, "Plasticity of regulatory grammar in human
promoters uncovered by MPRA-trained deep learning" (PMID 41639451). Coordinates are
hg19. Please cite it whenever you use these data. It is fetched by
`scripts/01_download_data.sh` and is not redistributed here.

The normalisation this workflow applies mirrors
[`vansteensellab/PARM_preprocessing_pipeline`](https://github.com/vansteensellab/PARM_preprocessing_pipeline)
(`scripts/normalize_counts.py`). The semantics of the `iPCR`, `pDNA_*` and `strand`
columns are documented by
[`vansteensellab/SuRE-variants-pipeline`](https://github.com/vansteensellab/SuRE-variants-pipeline),
which produced count tables of this shape; that pipeline is **not** executed here
and is cited for provenance only.

## Hand-curated content in this repository

`data/known_g4_controls.tsv` lists literature-validated G-quadruplex sequences with
their experimentally determined folding topology. It is used to benchmark and
calibrate the topology classifier (`18b`, `18c`) and to positively control the
G4Hunter implementation (`verify/test_g4hunter.R`). Each row cites its structural
basis and the buffer conditions in the `note` column; the underlying structural
determinations belong to the primary publications named there. The file is seeded
from the equivalent table in `G4_Promoter_Pipeline`.
