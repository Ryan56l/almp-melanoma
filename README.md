# Tumour sample selection across expression workflows | v3.0.1

This release accompanies a paired analysis of pancreatic, kidney and colorectal tumour expression data. It uses only identifiers from the additional expression platforms. It evaluates reproducibility of selection, without assigning a clinical interpretation to the selected cases.

This project is a new application of the scoring code from the earlier melanoma releases. Start here for the paired inventory experiments. Versions through v2.1.0 refer to the earlier analyses. The software is distributed under the MIT license. Third-party inputs remain with their providers. See LICENSE and SOURCES.md.

There are two ways to use the package. Use a new extracted directory for each run. Run all commands from the root of the extracted release. Use 64-bit Python 3.13 with assertions enabled. Software versions used for the analysis are listed in core/requirements.txt. The article describes these projects as P (pancreatic), K (kidney) and R (colorectal). A, B and C denote states in the post hoc update. The original F2 filenames use a and b for workflows.

## Figure 1B display correction

Version 3.0.1 extends the horizontal axis of Fig 1B to zero and adjusts the spacing of nearby points. The previous axis started at 40% and excluded the point for ESTROGEN_RESPONSE_EARLY in the colorectal project (one of seven shared cases retained, 14.29%). Both plotting entry points now check the range and counts. Panel B shows all 52 project–signature combinations with unchanged overlap counts (19 pancreatic, 17 kidney and 16 colorectal). The analysis, aggregate tables, selection counts and estimates are unchanged. The remaining figures are unchanged.

## Inspect the reported numbers and regenerate plots

The aggregate/ folder holds only non-patient-level tables. The main paper and appendix describe units. Figures use the same tables as the workbook. The plotting run used Arial with matplotlib 3.11.2 and Pillow 12.3.0. With other fonts, exact typography may vary. Openpyxl 3.1.5 was used for the workbook. Install the packages listed below within a local virtual environment. No third-party expression input is needed for this route.

    python -m pip install -r core/requirements.txt
    python -m pip install matplotlib==3.11.2 Pillow==12.3.0 openpyxl==3.1.5
    python check_tables.py
    python aggregate/07_figures.py
    python aggregate/16_tables.py .

The script creates five TIFF figures, a supplementary TIFF and previews under aggregate/figures. The workbook is created as aggregate/S1_Data.xlsx. The source data in aggregate/f2 retain the original scales. For example T in sensitivity_all is a proportion and T in summary_pp is in percentage points. Means across signatures give all 50 equal weight. The worksheets in S1 Data use percentage points or percentages unless labelled otherwise.

## Recompute from source data

Read core/README.md for URLs, filename conventions, Gene Expression Omnibus (GEO) processing, Hallmark checks and the annotation database. Use a fresh input directory and the two GPL family archives and GMT file as described there. From the S1 Code root, run:

    python core/prepare.py --source input --soft raw --gmt raw/h.all.v2026.2.Hs.entrez.gmt
    python core/run.py --source input --out . --extra-geo --verify-only
    python core/run.py --source input --out . --extra-geo --rscript Rscript
    python core/verify.py --out .
    python 04_path.py
    python check_tables.py --recomputed
    python 07_figures.py

The optional commands in replay/README.md reproduce the full GSVA and case-resampling cross-checks. They require the original third-party inputs as well as the freshly generated f2, private and results directories. The original three-study checks in core/check.R cover a smaller sample of scores. The replay directory covers all 121,600 scores. These are checks on the same data, not additional validation cohorts.

The f2, results, input and private directories produced by this second route are distinct from the shipped aggregate tables. Keep all downloaded sources and any case-level or membership intermediates in the local analysis environment. Do not redistribute participant-level inputs or third-party gene sets as part of the code. The public-source links, equivalent Hallmark release and digests are provided to enable direct retrieval. Original local records in core/history retain their original language and filenames. Their translated design and timeline are in S1 Appendix. Neither is a public preregistration.

Technical note. Numeric tables are the reproducibility targets. PNG and TIFF hashes may vary by platform and font version. The audit uses no network calls. No credentials are required by the scoring scripts. The source providers' own access conditions apply.

For Fig 3, the Path_summary worksheet includes counts of replaced selection slots and total slots. The denominator equals the quota times 50 signatures times two workflows. Individuals may occupy slots in several lists.
