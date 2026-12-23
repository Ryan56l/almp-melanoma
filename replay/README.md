# Full score and resampling check

Run from the root of a fresh copy of S1 Code, using the Python and R versions in `core/README.md`. Keep Python assertions enabled. Place the annotation database and the rebuilt Hallmark snapshot in `input/` alongside the other inputs listed in `core/inputs.tsv`. The checks use all 50 ordered signature names and the SHA-256 digest of each canonical membership. The source metadata may differ when rebuilding from GMT.

First complete `python core/run.py --source input --out . --extra-geo --rscript Rscript` and `python 04_path.py` to create `f2/`, `private/` and `results/`. Then run the following from the same directory.

    python replay/05_source.py
    python replay/01_prepare.py
    Rscript --vanilla replay/02_gsva.R
    python replay/03_compare.py
    python replay/04_pairs.py

* `gsva_inputs.tsv` reports the source checks, paired sample counts, gene inventories and exact comparisons against the member lists used by the main workflow.
* `gsva_summary/` compares all 121,600 unnormalized ssGSEA scores with the primary implementation after restoring its row-count scale. It also checks patient ranks, selection identities, overlap counts and the F2 interaction. N denotes the native row set with M3 members. A, B and C use (U2, M2), (U2, M3) and (U3, M3), respectively.
* `gsva_resampling/pairs.tsv` checks paired resampling by expanding repeated cases and ranking them anew, using the original seeds. The adjusted limits apply only to T. Post hoc percentile ranges describe the resampling distribution and may exclude the sample estimate, particularly for absolute changes. P, K and R refer to CPTAC-PDAC, CPTAC-CCRCC and GSE86566, respectively.

This is an implementation check on the same samples. Keep `input/`, `private/` (including `gsva_audit/`), `f2/input/` and case-level arrays local. The scripts create new outputs and stop if those outputs already exist.
