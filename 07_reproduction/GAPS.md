# Known gaps and scope limits

| Item | Status | Effect on reproducibility |
|---|---|---|
| Raw GWAS download and liftover to the harmonised table | Not scripted; logs not retained | Estimates are recomputable from the frozen 53-row table, but the raw-to-harmonised step is not end-to-end |
| Exact historical Python/NumPy/pandas versions of the MR run | Not recorded | Only the 2026-12-04 verification environment is locked |
| HPA release version behind the gene-set inputs | Not recorded | Rebuild depends on obtaining a comparable HPA release; retrieval date given |
| MCP-counter upstream commit/version | Not recorded | File included unmodified; repository and retrieval date given |
| KEGG and HPA redistribution | Not applicable here | Raw responses excluded; users obtain them directly |
| MVP full summary statistics | Not redistributed | Only 53 harmonised rows; derive further rows from the public source |
| Recruitment periods of the exposure GWAS | Not reported in accessible records | Stated as not reported in the manuscript |
| UK Biobank overlap with exposure samples | Cannot be quantified from available records | Manuscript states overlap cannot be excluded |
