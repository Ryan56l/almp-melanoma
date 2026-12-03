# ALMP reproduction materials — public-release candidate

Prepared 2026-12-04 for the Scientific Reports submission. This is a **candidate**, not a published archive:
no tag, no release and no DOI yet. Do not cite it as archived until the authors create a new tag and a new
Zenodo version DOI.

## What can be reproduced from this package
1. **MR estimates.** Starting from `03_mr/MR_input_core_hg38_v2.tsv` (53 harmonised variant rows), run
   `python 03_mr/mr_primary.py 03_mr/MR_input_core_hg38_v2.tsv out.tsv`. The output matches
   `03_mr/MR_primary_core_v4_expected.tsv` byte-for-byte; verified by the authors on 2026-12-04.
2. **Gene-set integrity.** `python 01_gene_set/verify_gene_set.py` checks the distributed GMT against its
   SHA-256, its six set sizes and the per-gene assignment table. No third-party file is needed.
3. **Gene-set rebuild.** `01_gene_set/build_gene_set.py` regenerates the GMT from the third-party inputs
   listed in `01_gene_set/INPUTS.md`. With those inputs the rebuild is byte-identical to the distributed file.
   The third-party inputs themselves are **not** redistributed; obtain them from HPA and KEGG under their terms.

## What is NOT implemented here
**End-to-end reproduction from the raw GWAS summary-statistic downloads to the harmonised table is not
scripted in this package.** The harmonised table records both hg37 and hg38 coordinates, the allele
alignment and the outcome-SE reconstruction, and `merge_mr4.py` is included, but the download and liftover
steps were performed upstream and their logs were not retained. The correct statement is therefore:
*all reported MR estimates are recomputable from the frozen harmonised input; the raw-to-harmonised step is
documented but not fully scripted.*

## Contents
- `01_gene_set/` frozen GMT, mapping and axis-assignment tables, build script, input instructions, verifier
- `02_mcp_counter/` unmodified MCP-counter marker table (GPL-3), official function file, separate alias map
- `03_mr/` MR script, harmonisation script, 53-row harmonised input, expected output, per-source licence review
- `04_environment/` environment of the 2026-12-04 verification run (not the historical run)
- `THIRD_PARTY_NOTICES.md`, `GAPS.md`, `MANIFEST.tsv`, `SHA256SUMS.txt`

No individual-level data are included. The only GWAS-derived file is the 53-row harmonised table; full
summary statistics are not redistributed.
