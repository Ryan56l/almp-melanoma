# Third-party data and reproducibility

## MSigDB 2025.1.Hs

The file controls/positive_controls_MSigDB_2025.1.Hs.gmt contains two selected Entrez-format rows from the [Broad Institute MSigDB release](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/).

- [HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION) from h.all.v2025.1.Hs.entrez.gmt, 200 IDs. See Liberzon et al., 2015, doi:10.1016/j.cels.2015.12.004.
- [REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION) from c2.cp.reactome.v2025.1.Hs.entrez.gmt, 321 IDs. Source Reactome, see Milacic et al., 2024, doi:10.1093/nar/gkad1025.

MSigDB contents copyright © 2004–2025 Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California. [MSigDB licence terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp). The two rows are provided under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). We extracted and combined these rows without changing names, URLs, IDs or their order. Marker exclusions are applied in the analysis only. Retain attribution, the licence link and any change notices when sharing. No endorsement is implied. No additional restrictions apply to these rows. This notice grants no licence to unrelated materials. [Reactome](https://reactome.org/license) dedicates its data to the public domain under CC0. This release uses the MSigDB-distributed version of the set with the attribution above.

## KEGG and local outputs

KEGG is copyright Kanehisa Laboratories. See [provider terms](https://www.kegg.jp/kegg/legal.html). The project used KEGG directly for five pathways. Neither MSigDB KEGG collection was used for these controls. The complete historical membership file, mixed GMT, unrestricted S1 export and reconstructable lists are omitted pending applicable permission. No pathway maps are included. S1 retains independently specified core and effector lists plus the reference markers. The omission of a pathway label does not imply absence from a pathway.

The code regenerates complete local results with authorised inputs. Keep raw results private. The updated export_tables.py exports only the checksummed publication versions of S1–S14. Earlier scripts may expose pathway membership. See [the KEGG provenance note](review/KEGG_provenance.md). For the submission comparison, review/verify.py checks the full S1 checksum, removes pathway membership fields and pathway-only rows in memory, then compares the public S1. The single-cell analysis still uses all 22 core genes. Access options are in REVIEW.md.
