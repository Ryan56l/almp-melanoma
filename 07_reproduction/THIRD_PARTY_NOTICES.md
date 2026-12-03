# Third-party components (no raw third-party responses are redistributed here)

| Component | Files | Source | Licence / terms | Status in this package |
|---|---|---|---|---|
| ALMP gene set | `01_gene_set/ALMP_gene_set_v1.gmt` and tables | Author-generated | Author-owned | Included |
| Gene-set build inputs | not included | HPA, HGNC, KEGG (retrieved 2026-10-08) | Their own terms | **Excluded**; `INPUTS.md` explains how to obtain them |
| MCP-counter marker table and function file | `02_mcp_counter/` | ebiomisc/MCPcounter (retrieved 2026-10-14) | GPL-3 | Included unmodified; full licence at gnu.org/licenses/gpl-3.0.txt |
| Symbol alias map | `02_mcp_counter/symbol_alias_fix.tsv` | Author-generated | Author-owned | Included separately; original table unchanged |
| MR scripts | `03_mr/mr_primary.py`, `merge_mr4.py` | Author-generated | Author-owned | Included |
| Harmonised GWAS-derived table | `03_mr/MR_input_core_hg38_v2.tsv` | Derived from published summary statistics | Source terms apply; no individual-level data | 53 rows only; full statistics not redistributed |

No single licence covers the package. See `03_mr/LICENSE_REVIEW.md` for per-dataset access terms.
