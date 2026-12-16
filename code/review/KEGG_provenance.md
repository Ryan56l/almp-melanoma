# Provenance of the archived pathway component

## Records and release boundaries

The study used a project snapshot dated 8 October 2026. The retained scripts address the [KEGG REST API](https://www.kegg.jp/kegg/rest/). The API is provided for academic use by academic users. Follow the current [KEGG terms](https://www.kegg.jp/kegg/legal.html) and any applicable agreements before access or transfer. This supplement contains neither the per-gene pathway table nor the combined membership list. A confidential review channel does not itself confer redistribution rights. This use of KEGG is distinct from the MSigDB control sets.

## Audit of the archived lists

The project extracted gene symbols from the GENE fields of four human pathways. Counts in the original order were hsa00071 (43), hsa04979 (52), hsa00600 (55) and hsa00564 (104). For hsa01212, the project used a module-based approximation. The eight recorded module IDs were M00082, M00083, M00085, M00086, M00087, M00415, M00861 and M00873. These are the modules documented by the scripts and cached files. They need not exhaust the current pathway. We do not use the number of modules currently returned by a web page.

The archived parser retained K identifiers at the start of indented module lines. The union contained 39 unique KEGG Orthology identifiers. The project script used link/hsa to map those identifiers, then list for human entries, retaining the first symbol before a comma and removing duplicates in order of appearance. The archived hsa01212 list contains 25 human genes. We verified the union and the stored gene list against the corresponding frozen inputs. We cannot independently verify the historical intermediate web responses or establish that this parsing captured every possible entry. The historical download scripts disabled certificate checks and were excluded from the release.

The five lists contained 279 distinct pathway–symbol pairs and 262 distinct symbols. In the local GMT, row 2 sorts the 262 symbols. Row 6 concatenates the 22 core genes, the five lists in the order given above, and the 39 effector genes. Deduplication by first occurrence gives 308 symbols. Raw historical S1 adds eight reference markers. The public S1 lists 69 genes, with pathway membership flags removed. None of the scoring inputs were changed for publication.

## Rechecking the historical inputs

The optional local command below requires authorised copies of the original project caches. It runs offline and reports aggregate checks only. It is not required for public S11–S12 or UCell checks. If the caches are unavailable, reviewers may ask the editor to relay an author-run check. The required cache names are mod_<module>.json for each module, ko_union.json, pw_<pathway>.json for the four direct pathways, hsa01212_genes.json and seg13.json. The input directory must contain ALMP_pathway_membership_v1.csv and ALMP_gene_set_v1.gmt.

    python code/review/verify_pathways.py path/to/cache path/to/inputs

This establishes agreement between stored records, not historical API authentication. A current reconstruction should be versioned separately and differences in coverage and membership reported. Do not substitute newly acquired files into the frozen workflow or bypass the hashes.
