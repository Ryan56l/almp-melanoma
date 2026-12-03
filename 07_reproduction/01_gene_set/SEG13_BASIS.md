# `inputs/seg13.json` — what it is and where it comes from

This file is **author-defined**, not a third-party response, and is therefore redistributed here.

- `seg1` — the 22-gene adipokine core named in the frozen protocol (v1.3, section 6.2).
- `seg3` — the 39-gene effector segment named in the same protocol section.

Content: two arrays of HGNC symbols. `build_gene_set.py` uses them for segment membership only; the
tissue-composition vs candidate-intrinsic **axis** call is computed separately from HPA values, and the
per-gene `basis` column of `ALMP_gene_axis_assignment_v1.csv` records the outcome of that call.

Two deviations from the protocol's literal wording are recorded in the assignment table rather than here:
PLIN2, PLIN3 and PLIN5 were moved from the composition axis to the intrinsic axis in v1.1 after HPA showed
non-adipose dominance; the entry remains in `seg3` because segment membership and axis assignment are
different fields.
