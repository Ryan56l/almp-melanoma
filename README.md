# Adipokine–lipid metabolic programme (ALMP) in cutaneous melanoma — analysis code


[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23621571.svg)](https://doi.org/10.5281/zenodo.23621571)

Archival analysis code for the manuscript *"Stromal associations and melanoma-cell expression
of an adipokine-linked lipid programme: a cross-cohort transcriptomic analysis"*.

This repository contains **the scripts that produced every number, figure and table** in the
manuscript. It is a **transparency archive, not a turnkey pipeline**: scripts are kept in the
form in which they were run, and file paths are hard-coded to the author's local directory
layout (see *Running the code* below).

---

## What the study does

A 308-gene adipokine–lipid metabolic programme (ALMP) is defined by an **external** criterion
(HPA adipose nTPM ≥ 10 AND adipose / max(non-adipose) ≥ 3), not by differential expression in
the data at hand. The programme is then decomposed into a 22-gene adipokine core, a 247-gene
lipid-pathway segment and a 39-gene executor segment, and along a second axis into
**16 tissue-compositional** and **292 tumour-intrinsic** members.

The paper reports (i) that the 22-gene core follows estimated tissue composition rather than a
uniform tumour-cell signal, and that this core exceeds the full 308-gene programme in its
association with a transcriptome-derived fibroblast score (TCGA-SKCM Δρ = 0.45, four scoring
specifications; a 57-lesion stage IV array cohort Δρ = 0.26 under GSVA ssGSEA), (ii) that melanoma-cell expression is supported for a subset of the
292-gene remainder, and (iii) a dated causal audit (two-sample MR, top cis-eQTL ratio screen,
restricted-variant colocalisation) that is **negative** across all layers. Four claims were
withdrawn during the analysis and the withdrawals are reported in the manuscript.

> **Scope note (revised 2026-12-01).** Composition estimates are derived from the same
> expression matrix as the scores; an association with them is not independent measurement of
> cellular origin, and the 292-gene set is a *candidate* remainder defined by an adipose-excess
> rule, not a validated malignant-cell programme. `02_analysis/17` uses the GSE115978 tumour ID
> (`samples`) as the pairing unit; 16 Tirosh tumours overlap GSE72056 and one tumour ID appears in
> both source cohorts, so the non-overlapping subset — not the full dataset — is the only unit that
> can serve as an independent check.

## Repository layout

| Directory | Contents |
|---|---|
| `01_fetch/` | data acquisition from cBioPortal, GEO, GTEx and CCLE |
| `02_analysis/` | deconvolution, scoring, coupling, composition adjustment, MR/SMR, single-cell, cell-line validation |
| `03_figures/` | figure-generating scripts (Figures 1–7) |
| `04_tables/` | Tables 1–2 and Supplementary Tables S2 and S5 |
| `05_assemble/` | word counting, source verification and manuscript assembly |
| `99_superseded/` | implementations that were discarded and are archived only for transparency |
| `MANIFEST.tsv` | file-by-file description and MD5 |
| `DATA_SOURCES.md` | every accession, version and retrieval date |

## Analysis order

```
01_fetch/            →  raw expression, genotypes, cohort tables
02_analysis/01–05    →  scores, deconvolution, coupling
02_analysis/06       →  random gene-set negative control
02_analysis/07       →  cis-SMR / HEIDI / colocalisation
02_analysis/08       →  single-cell localisation (GSE72056)
02_analysis/09–11    →  external validation, direction screen, LASSO-Cox (exploratory)
02_analysis/12       →  full-transcriptome recount (gene-universe discipline)
02_analysis/12b      →  re-validation of all 21 gene sets on the full transcriptome
02_analysis/13*      →  composition adjustment and identifiability  ← the P0 analysis
02_analysis/13e–i    →  the same ladder re-run on all 472 tumours (sensitivity archive)
02_analysis/14–16b   →  melanoma cell-line validation, lineage audit, detection tiers
02_analysis/15       →  cross-platform rank calibration
02_analysis/17       →  single-cell localisation in GSE115978 (non-overlapping subset; see scope note)
03–05                →  figures, tables, assembly
```

## Where each supplement comes from

| Item | Producing script |
|---|---|
| Figure S1 (a–f) | `03_figures/figS1_cellline_audited.py` (data: `02_analysis/16`, rank note: `02_analysis/15`) |
| Figure S2 (a–d) | `03_figures/figS2_two_cohort_scRNA.py` (data: `02_analysis/17`) |
| Table S1 | constructed from the HPA adipose criterion; axis assignment audited in `02_analysis/16b` |
| Table S2 (blocks a–g) | `04_tables/tableS2_sensitivity.py` |
| Table S3 | `02_analysis/03`, `04` and `10` |
| Table S4 (a–b) | narrative crosswalk; no computation |
| Table S5 | `04_tables/tableS5_gene_detection.py` (fractions), `02_analysis/16b` (tiers) |

## Superseded code

`99_superseded/gse115978_subset_universe.py` scored the GSE115978 cells on a 308-gene subset
matrix rather than on the full transcriptome. Ranking within a subset returns a *within-set*
rank rather than a rank relative to the transcriptome, so the first version of Figure S2 was
recomputed with `02_analysis/17` and the subset version is archived here only. Both the
manuscript Methods (§2.2) and Figure S2 state the rule that was violated.

`99_superseded/fig5_cellline_panel_withdrawn.py` produced a cell-line candidate panel that was
not carried into the manuscript.

## Two rules that the code enforces

1. **Gene-universe rule.** Enrichment scores are computed on the **full transcriptome**, never
   on a subset matrix, and both sides of any comparison use the same universe
   (`02_analysis/12_full_transcriptome_recount.py`, `13_purity_deconfound.py`).
2. **Pre-specified model.** The primary MR estimate is a multiplicative random-effects IVW
   (`02_analysis/07_smr_heidi_coloc.py` and the SAP, Supplementary Table S4b). Alternative
   estimators are reported as sensitivity analyses only.

## Running the code

* Python 3.13 with `numpy`, `scipy`, `pandas`, `matplotlib` (see `requirements.txt`);
  R 4.6.1 with `GSVA`, `quantiseqr`, `survival`, `glmnet` (see `environment.txt`).
* Each script begins with a path block. Replace the two roots
  (`ROOT`, and where present `DATA` / `OUT`) with your local checkout before running.
* Scripts are ordered rather than idempotent: later scripts read tables written by earlier
  ones. `MANIFEST.tsv` gives the intended order. Its MD5 and byte counts refer to the
  Git-normalized file content stored in the release archive, so checksums are not affected
  by Windows-versus-Unix line-ending conversion on checkout.

## Data

No primary data are redistributed here. Every input is public and listed with its accession,
version and retrieval date in `DATA_SOURCES.md`. TCGA-SKCM and CCLE expression were retrieved
through the cBioPortal API; GTEx and the four ICB cohorts from their original repositories.

## Licence

Code: MIT (`LICENSE`). Data remain under the terms of their original repositories.

## Contact

Liu Chenrui — Kunming University of Science and Technology — chenruiliu@stu.kust.edu.cn

## Revision of 2026-12-02 (v1.2.0)

- Added `06_validation/`: external-cohort reanalysis, TCGA same-sample Δρ, single-cell audit and the
  GDC slide/RNA metadata inventory, with the result tables they produce.
- Fixed two implementation defects carried by the earlier external-cohort script: per-symbol probe
  collapse now keeps the highest-mean probe (it previously kept the first), and ssGSEA now calls
  GSVA `ssgseaParam(normalize = TRUE)` (it was a hand-written implementation).
- `03_figures/fig4_group.py`: panel f added (Δρ with patient-bootstrap intervals); panel e now marks
  Benjamini–Hochberg q across the six collections rather than raw p.
- `03_figures/figS3_pre_registration_timeline.py` added, because the previous timeline figure had no
  archived generator.
- Data-source table extended with GSE22153/GSE22154 and the note that they are one publication family.

## Reproduction materials (2026-12-04)

- `07_reproduction/` carries the materials released with the Scientific Reports submission: the frozen
  ALMP gene set with its build script and author-owned segment definition, the unmodified MCP-counter
  marker table with a separate alias map, and the MR primary script with its 53-row harmonised input.
- What is reproducible: all reported MR estimates are recomputable from the harmonised input, and the
  gene set is rebuildable from the inputs listed in `07_reproduction/01_gene_set/INPUTS.md`.
- What is not: the raw-GWAS-download-to-harmonised-table step was not scripted, and its liftover log was
  not retained. Third-party raw responses (HPA, HGNC, KEGG) are not redistributed.
- `MANIFEST.tsv` at the repository root lists every tracked file with MD5 and byte size, computed over the
  stored bytes; `.gitattributes` pins `-text` so a checkout reproduces those bytes.
