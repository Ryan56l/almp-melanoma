# Gene-set scoring and the ranking background shape associations with fibroblast-related RNA in melanoma

**Analysis code v2.0.1 · manuscript analysis v17**

Analysis code for a secondary study of public melanoma transcriptomes. The workflow compares nested gene sets, single-sample gene set enrichment and mean expression scores, ranking backgrounds, RNA reference sources and microarray scales. It includes computational checks for TCGA-SKCM and GEO series GSE65904, GSE46517 and GSE72056. The release omits individual-level files and the full KEGG-derived lists. Exact replay requires additional authorised inputs. See code/RIGHTS.md for the two MSigDB 2025.1.Hs records distributed under CC BY 4.0.

## Use this version

Download the [v2.0.1 release](https://github.com/Ryan56l/almp-melanoma/releases/tag/v2.0.1). Version 2.0.1 adjusts the layout of Figures 2 and 4 for full-page display and increases histogram border widths. The analyses and table values are unchanged from v2.0.0. Version 1.3.0 addresses an earlier analysis. The repository default branch may still show earlier work. This release contains the code directory from Additional file 2. Cite the tagged version and see CITATION.cff for authorship.

- [Reviewer instructions](code/REVIEW.md) describe the table-only check, the single-cell package comparison and full offline replay. Commands that read manuscript tables require the matching Additional file 1 extracted as a sibling directory named supplementary. The publication tables are not bundled in this source release.
- [File inventory](code/review/inputs.tsv) identifies all 14 frozen inputs. Only the two-row MSigDB file is bundled. Exact reproduction depends on permission to use the matching historical files.
- [Methods and dependencies](code/README.md), [matrix and scale checks](code/matrix_scale/README.md), [KEGG provenance](code/review/KEGG_provenance.md) and [cBioPortal query](code/review/cbio/README.md) document the computational workflow and its limits.

## Local integrity check

From the archive root, use Python 3.12 or later. No data or network access is required.

~~~shell
python verify_release.py
~~~

Do not put local inputs or unfiltered output tables in a public repository. For enquiries during peer review, contact the corresponding authors through the editor.

## Licence

The repository MIT licence applies to the original project code. The MSigDB rows in code/controls are governed by CC BY 4.0. Preserve their [attribution and notice](code/RIGHTS.md). No rights to third-party databases or excluded data are conveyed by the software licence.
