# Matrix source and expression scale checks

The code in this folder extends the v17 workflow. No patient-level data are distributed here. See the supplementary table guide for definitions and the sources of the scale decisions. Python reads the 14 frozen inputs, checks all 14 SHA-256 digests, and rebuilds scores directly from expression data. It also compares sample membership, reference ranks, gene coverage and baseline estimates with archived v17 outputs. Those comparisons require the original outputs or an exact v17 replay. The source manifest must be the original v17 manifest. The rank-only derivative cannot substitute for expression inputs.

## Reproduction

Use the unpacked v17 local reproduction directory as SRC, containing manifest.tsv, inputs/ and expected/. If the licensed inputs are available separately, first run the parent code package with its own environment. To build the same layout from a fresh parent replay, copy its results/ directory as expected/ into a new local folder alongside its inputs/ directory and the original manifest.tsv. Use new destinations for all commands. Keep all data-bearing directories private. See the parent README for limitations on the original cBioPortal export.

The extension was run with Python 3.13.14 and the versions in requirements.txt. R 4.6.1 used GSVA 2.6.6, data.table 1.18.6.1, R.utils 2.13.0 and matrixStats 1.5.0. Install org.Hs.eg.db 3.23.1 in R. Use its extdata/org.Hs.eg.sqlite file for the Entrez–Ensembl crosswalk. The SQLite digest appears in checks/environment.txt. Use an R library with these packages installed. On Windows use a UTF-8 locale. The commands below run from this directory in PowerShell with the appropriate Python environment active.

```powershell
$env:LC_ALL='English_United States.utf8'
$env:LANG='en'
$src='C:/analysis/v17'
$out='C:/analysis/checks_new'
$db=Rscript -e 'cat(system.file("extdata","org.Hs.eg.sqlite",package="org.Hs.eg.db"))'
python audit1.py $src $out --db $db
Rscript independent.R $src $out "$out/Rchecks"
Rscript geo_check.R $src $out "$out/Rchecks/GEO.tsv"
python plot.py $out "$out/FigS2"
```

The S15–S19 tables are the primary additional outputs. plot.py can also run directly on a directory with S15_TCGA.tsv and S17_GEO.tsv alone. It creates FigS2.pdf and FigS2.png. The background_map.tsv file is regenerated from the annotation database. Only summary checks and hashes are bundled here. The v17 bootstrap uses seed 20261213. A separate R replay uses set.seed(20261216), explicit cluster sampling and a maximum allowed absolute interval endpoint deviation of 0.015 for seven specified comparisons. This tolerance applies only to Monte Carlo variation. The R estimates use the same membership definitions and are computational cross-checks, not external validation. Checks on the array data use archived sample selection and gene backgrounds and independently aggregate the probes. Original R and Python session details are retained separately from the extension environment.

