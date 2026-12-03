# MR reproduction

## What is here
- `mr_primary.py` — the script that produced the reported primary estimates (pure Python; multiplicative
  random-effects inverse-variance weighting; also computes exploratory weighted-intercept regressions and
  Cochran's Q). Not a TwoSampleMR wrapper.
- `merge_mr4.py` — builds the harmonised input: aligns effect alleles, records palindromic variants, converts
  OR to log-OR by z = Phi^-1(1 - p/2) and back-calculates the outcome SE, and carries hg37 and hg38 coordinates.
- `MR_input_core_hg38_v2.tsv` — 53 harmonised variant rows (columns include dataset, label, rsid, hg38/hg37
  positions, ea/nea, flipped, palindromic, beta_exp, se_exp, p_exp, beta_out, se_out, or_out, p_out, n).
- `MR_primary_core_v4_expected.tsv` — the expected output, so a rerun can be compared row by row.

## Run
```
python mr_primary.py MR_input_core_hg38_v2.tsv rerun.tsv
```
Compare `rerun.tsv` with `MR_primary_core_v4_expected.tsv`. The 2026-12-04 review run matched every reported
row; the manuscript values (leptin BMI-adjusted OR 0.672, 95% CI 0.422–1.070; adiponectin 0.880, 0.706–1.099;
resistin 0.910, 0.813–1.018) come from this output.

## Processing records: what exists and what does not
- Dataset accessions and sample sizes: `LICENSE_REVIEW.md` table and the project metadata table.
- Genome build: exposures hg19/GRCh37; the harmonised table carries both hg37 and hg38 coordinates.
- Liftover: performed upstream of `merge_mr4.py`; **the liftover script and log were not retained**.
- Allele harmonisation and outcome SE reconstruction: implemented in `merge_mr4.py` (inspectable).
- Download dates of the source summary statistics: **not recorded**.
- Historical run environment (exact Python/NumPy/pandas versions used in 2026-10): **not recorded**;
  `04_environment/` documents the 2026-12-04 review environment only.
