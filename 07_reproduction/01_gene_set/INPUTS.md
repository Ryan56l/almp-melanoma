# Gene-set inputs: sources, endpoints and required JSON shape

> **Provenance note.** The retrieval guidance below was reconstructed on 2026-12-04 for this package. It is
> **not** the original command log (that was not retained), and HPA/HGNC/KEGG release content changes over
> time, so a rebuild from today's downloads is **not guaranteed** to be byte-identical to the distributed GMT.
> The distributed file itself is fixed and is the reference.

Place every file in `01_gene_set/inputs/` with the exact names below. `seg13.json` is author-owned and is
already included; the other seven come from third-party sources and are not redistributed.

| File | Source | What the script reads |
|---|---|---|
| `hpa_tissue_v2.json` | Human Protein Atlas | per-gene tissue RNA in nTPM |
| `hgnc_check.json` | HGNC | `hgnc_id`, `location` |
| `pw_hsa00071.json` | KEGG hsa00071 fatty acid degradation | array of gene symbols |
| `pw_hsa04979.json` | KEGG hsa04979 cholesterol metabolism | array of symbols |
| `pw_hsa00600.json` | KEGG hsa00600 sphingolipid metabolism | array of symbols |
| `pw_hsa00564.json` | KEGG hsa00564 glycerophospholipid metabolism | array of symbols |
| `hsa01212_genes.json` | KEGG hsa01212 fatty acid metabolism | array of symbols |
| `seg13.json` | Author-defined | `seg1` (22 core genes) and `seg3` (39 effector genes) |

## HPA
Endpoint templates (column codes follow the HPA download documentation; confirm against the current release):
- per gene: `https://www.proteinatlas.org/<ENSG>.json`
- search/download: `https://www.proteinatlas.org/api/search_download.php?search=<SYMBOL>&format=json&columns=g,rnatsm&compress=no`

Required shape — an object keyed by gene symbol, each value containing tissue keys whose names include
`adipose`, `skin`, `liver`, `skeletal muscle`, `lymph node` and `esophagus`, with numeric nTPM strings:

```json
{"LEP": {"Gene": "LEP",
         "Tissue RNA - adipose tissue [nTPM]": "288.5",
         "Tissue RNA - liver [nTPM]": "12.1",
         "Tissue RNA - skin [nTPM]": "31.0",
         "Tissue RNA - skeletal muscle [nTPM]": "4.2",
         "Tissue RNA - lymph node [nTPM]": "2.0",
         "Tissue RNA - esophagus [nTPM]": "3.1"}}
```
The script matches keys by substring (`adipose`, `skin`, `liver`, `muscle`, `lymph`, `esophagus`), so extra
tissue columns are harmless.

## HGNC
- `https://rest.genenames.org/fetch/symbol/<SYMBOL>` with header `Accept: application/json`
- alias fallback: `https://rest.genenames.org/search/alias_symbol/<SYMBOL>`

Required shape — only two fields are used:

```json
{"LEP": {"hgnc_id": "HGNC:6553", "location": "7q32.1"}}
```

## KEGG: from REST response to a symbol array
1. `https://rest.kegg.jp/link/hsa/hsa00071` returns two tab-separated columns of KEGG gene IDs, e.g.
   `hsa:31<TAB>hsa:19`.
2. `https://rest.kegg.jp/list/hsa` returns `hsa:<id><TAB>SYMBOL;description`.
3. Join on the KEGG gene ID, keep the token before `;`, drop duplicates, and write a JSON array:

```json
["ACAA2", "ECI2", "CYP2U1"]
```
4. Save as `pw_<pathway>.json` for the four `pw_*` pathways, and as `hsa01212_genes.json` for hsa01212.

## Rebuild
```
python 01_gene_set/build_gene_set.py
```
Outputs go to `01_gene_set/rebuilt/`; the frozen `ALMP_gene_set_v1.gmt` is never overwritten.
`python 01_gene_set/verify_gene_set.py` checks the frozen file without needing any third-party input.
