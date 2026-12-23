# Reproducing the three paired tumour analyses

This directory contains the code for the main inventory experiment (F2), a secondary inventory, and the score inputs to the later A/B/C analysis. The optional GPL10558 comparison is also post hoc. P and K share the same two processing workflows. R compares two library preparations. All comparisons are within project.

## Environment

The replay used 64-bit Python 3.13.14 with the packages in requirements.txt and the standard SQLite module. The independent score check used R 4.6.1 with GSVA 2.6.6 (Bioconductor RELEASE_3_23, git prefix 359c674). The exact GSVA source is available from the [Bioconductor archive](https://bioconductor.org/packages/3.23/bioc/src/contrib/Archive/GSVA/GSVA_2.6.6.tar.gz). Use a clean Python environment. Run commands from the parent of core. Keep Python assertions enabled. Preserve line endings when extracting the archive because historic hashes cover raw bytes.

    python -m pip install -r core/requirements.txt

On Windows, if HDF5Array cannot initialize under a non-ASCII temporary path, set TMPDIR, TEMP and TMP for the session to an existing, writable ASCII-only directory and use a locale available on the host. This was needed for the R check on the replay machine. No API tokens are needed by the analysis scripts.

## Obtain the inputs

Use a new local folder named input. Column source in inputs.tsv gives the retrieval location of each input and path gives its required filename relative to input. Obtain files directly under the applicable source terms. Source matrices, patient scores, gene memberships and annotation databases are excluded from this package.

* P and K. Place the five original compressed CPTAC files in input/cptac. The analysis uses the BCM upper-quartile log2(x+1) matrices, WashU FPKM matrices, and the clinical table to verify case codes. Only exactly matched tumour columns enter. The original access used [Zenodo record 8394329](https://zenodo.org/records/8394329) and the [file index](https://zenodo.org/api/records/10573663/files/index.tsv/content). The historical API response and index are not required when the five file hashes match.
* R. Save the series matrices for GSE86562 and GSE86564 under the shorter names in inputs.tsv. Also obtain both compressed NCBI processed TPM matrices. Preserve all compression and file order. Pair by the US labels after verifying title and source agree.
* Third-party inventories. Download the GSE2034 and GSE64555 series matrices under their specified names. Store the two GPL family SOFT archives in a separate folder named raw, retaining their original filenames. Only the platform table through the end marker is needed from these very large archives. The conversion below preserves its bytes. Third-party expression values do not enter the calculations.
* Gene mapping. Extract the file ending in extdata/org.Hs.eg.sqlite from the [org.Hs.eg.db 3.23.1 source archive](https://bioconductor.org/packages/3.23/data/annotation/src/contrib/org.Hs.eg.db_3.23.1.tar.gz) into input. Alternatively use --db to point to the installed database. Mapping is restricted to mutually unique Ensembl and Entrez identifiers.
* Signatures. The original source was the [human Hallmark web collection](https://www.gsea-msigdb.org/gsea/msigdb/human/genesets.jsp?collection=H) without a frozen release label. The [2026.2.Hs Entrez GMT](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/h.all.v2026.2.Hs.entrez.gmt) provides all 50 identical memberships. Save it as raw/h.all.v2026.2.Hs.entrez.gmt. Its SHA-256 is a26578a72aed3171fffce4d2cda8672c41783f4deb7a3743f16b3f5af82b355e. The release is an independently checked equivalent source. Matching members cannot identify the historic release uniquely. Cite [Liberzon et al.](https://pubmed.ncbi.nlm.nih.gov/26771021/) and observe [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp).
* Optional third inventory. Obtain both entries in extra_inputs.tsv if using --extra-geo. GSE65904 contributes measured probe IDs for GPL10558. The optional --geo-matrix accepts an alternative local path to precisely the same compressed series matrix.

    python core/prepare.py --source input --soft raw --gmt raw/h.all.v2026.2.Hs.entrez.gmt

Alternatively use --html raw instead of --gmt and supply all 50 saved HTML pages as SIGNATURE_NAME.html in raw, using the URLs in hallmark_checks.tsv. That table reports each historic page digest and the digest of the sorted, unique, comma-separated decimal member IDs without a trailing newline. The GMT route uses a provenance marker in the HTML column, so its reconstructed file differs bytewise. The runner verifies all 50 membership digests and their ordering. Changes in any member fail the check. A file created from another source should be placed in a fresh directory.

## Run

    python core/run.py --source input --out work --extra-geo --verify-only
    python core/run.py --source input --out work --extra-geo --rscript Rscript
    python core/verify.py --out work

Omit --extra-geo in both commands to skip the post hoc third inventory. Omit --rscript Rscript to skip the independent R check. The reported analysis included both. A new run requires fresh f2 and private subdirectories and does not overwrite prior results. If a later script such as 04_path.py reads private relative to itself, use --out . from that script's directory in an extracted copy of the submission code. The work examples above assume a separate output directory.

## Reading the outputs

* f2/P, f2/K and f2/R hold each project's results. Keep private/, *.npz and f2/input/ local. They contain intermediate data, including sample-level arrays or portions of source matrices.
* f2/summary_pp.tsv reports sample counts, quotas, inventory sizes, and effects in percentage points. J = D10 + D01 − D00 − D11 for disagreement D. The primary endpoint T = J3 − J2 holds the 50 member sets fixed within a project. Retained members can differ between projects. Paired case resampling uses 5,000 draws, and the T intervals use the 0.05/6 and 1−0.05/6 quantiles. Fixed signatures remain together in each draw. f2/intervals_all.tsv and the project-level signatures.tsv use fractions for disagreement, contrasts and turnover. Multiply those fields by 100 for percentage points. Count and indicator columns retain their original units.
* f2/decomposition_pp.tsv shows the base and actual values. For J, change equals T. Both sets of simulated means and percentile limits are shifts from J2. Each random reference uses 199 draws on the same patients. The central ranges describe simulated inventories. The case bootstrap appears in a separate table. The stratum-matched controls use rank deciles crossed with five nonzero-frequency bins. Monte Carlo standard errors refer to the simulated means.
* f2/sensitivity_all.tsv contains the wider GPL570 inventory, alternate quotas, rank ties, unweighted ranks, reversed case order and the expression-mean control. f2/direct_all.tsv and the subgroup and stability tables contain follow-up analyses. The original code variable joint measures a gain over native agreement. change_H is the signed difference in agreement between the two harmonized states.
* Optional geo_raw_pp_all.tsv and geo_equal_pp_all.tsv compare inventories with membership fixed to the stricter three-inventory intersection. These values must be interpreted within that experiment. For matched sizes, 199 draws trim only the longer inventory and retain the entire common intersection. The fields gain and delta_J are agreement and interaction differences in percentage points, respectively. Subtract the value for the shortened GPL10558 inventory from the corresponding GPL570 value. The two turnover metrics report unsigned changes. This comparison has a different protected membership from F2.
* private/P.npz, K.npz and R.npz each store six sample-by-signature score arrays A1 through C2, with companion TSV files of sizes and names. A uses pairwise membership and background. B updates members only. C also restricts the ranking background. B and C must reproduce the F2 scores exactly. The later path script computes signed agreement changes, turnover and retention for these states.
* The optional R check uses three sample positions, six states, fifty signatures and three projects. The verifier checks 2,700 scores against the 1e-6 raw-scale tolerance. The Python verification uses expected/ for aggregate checks at absolute and relative tolerance 1e-9. No expected result is used to calculate a score.

## Provenance and limits

The unmodified original plans and lock records in history/ document local chronology. No public preregistration or external timestamp is claimed. Some records include hashes of unrelated discovery files and earlier helper scripts. These are provenance, not dependencies. history/source_hashes.tsv maps earlier script hashes to this distribution. stats.py preserves the original scoring kernel byte for byte. Other adaptations isolate the input paths, remove unrelated analyses, and separate output from input. The aggregate comparators cover only P, K and R. File hash equality can depend on serialization and line endings. The numerical checks are intended for independent reproduction across environments.

The analytic scripts do not adjudicate whether the selected tumours were biologically correct and do not use treatment outcomes. A different database release or a source update that fails the checks requires documenting the discrepancy before attempting a separate analysis.
