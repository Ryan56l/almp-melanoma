# Supplementary tables and figure

Each TSV file is UTF-8. NA means unavailable or inapplicable. In S3–S7 and S9–S10, low and high are patient-bootstrap percentile 95% limits, B is the number of draws. Calculations precede rounding. n counts specimens. A group difference has no single denominator. Delta is the correlation of the core with the RNA reference minus the correlation of the programme with that reference.

| File | Contents and interpretation |
|---|---|
| S1 | Public subset of the frozen table. The 22 core genes, 39 effectors and eight markers retain their identifiers and coverage fields. The pathway-only rows, pathway IDs and overlap flags are omitted. The complete S1 remains local. |
| S2 | Eight official fibroblast markers. matched is based on unique observed Ensembl rows in Xena. |
| S3 | Main correlations, score sensitivities and specimen strata. The 06 minus 01 difference uses joint patient sampling. The last two rows compare scoring methods. The single 07 specimen is in the overall group. |
| S4 | DNA purity subset, before and after rank adjustment. Change is adjusted minus unadjusted delta. |
| S5 | Primary TCGA module scores. Counts are after overlap removal within each set. Estimates are correlations, core_minus_set and set_minus_full are paired differences. |
| S6 | EMT and ECM controls, intact and marker-excluded. shared counts direct overlaps with the eight markers. Same paired difference conventions as S5. |
| S7 | Core omissions with programme fixed. The pair is RARRES2 and SERPINE1. Fig. S1 displays set_minus_full and its pointwise limits. core_minus_set quantifies the decrease relative to the original core. |
| S8 | Five empirical reference distributions, each with 5,000 sets. q025 and q975 are distribution quantiles, not confidence limits. count uses the stated tail and unrounded threshold. Fallback counts unmatched slots per set. For the expanded group, only the 283 additions are sampled. |
| S9 | GSE65904 and TCGA type 06 on 19,776 common variable genes. Strict coverage 22/272, Entrez-only coverage 22/304. Differences subtract GSE65904 from TCGA under independent sampling. Nodes are nested in GSE65904. |
| S10 | GSE46517 and TCGA types 06+07 on 12,170 common genes, 17/230 used. Only within-cohort intervals. |
| S11 | Patient-compartment cell counts and medians, U for positive UCell formula and A for AUCell. Only observed compartments appear. The submission copy uses P01–P19 assigned in order of first appearance. The local replay retains original study codes. All measured fields are identical. |
| S12 | Median paired difference, malignant minus comparator. Paired counts include zeros. Nonzero counts enter signed ranks. q covers all 16 tests. min5 columns restrict both compartments to at least five cells. No inferential test for the restriction. |
| S13 | Balance of each draw against its target. Outside and within target the 22 core genes. Expanded targets the 283 additions alone. Summaries refer to the sampled portion, excluding the fixed core. See below for definitions. |
| S14 | Supply in each target stratum. The deficit is max(required − available, 0). Its sum is the number of fallback slots per draw. Only strata with positive demand are listed. |

## How to read the comparisons

In S3 and S9, method difference subtracts Δρ for a mean-based score from Δρ for ssGSEA on the same specimens and patient draws. In S9, D is Δρ in TCGA 06 minus Δρ in GSE65904. The interaction is D for ssGSEA minus D for the indicated mean. It is a difference between dependent contrasts. The cohorts are treated as independent, and methods within cohorts are paired. These pointwise intervals do not adjust for method selection or multiplicity. Entrez only changes membership under ssGSEA. It is outside the method comparison.

## Matching in TCGA

A midrank r among N values receives bin ceil(10 × (r − 0.5) / N). Ties stay together. Some bins can be empty. Stratum = 100 × mean bin + second bin. Means and standard deviations use log2(x+1). The positive fraction counts specimens with x > 0. Bins use the full 20,339-gene matrix, with the exception specified for the primary rule. The primary label denotes the reporting rule chosen during revision. None was preregistered.

* primary uses bin 11 for genes positive in all specimens and ranks the rest within the remaining genes.
* pooled ranks the positive fraction across all genes, including fully detected genes.
* variance uses the sample SD across all specimens in place of detection. The latter two rules are for expansions only.

S13 mean_log, positive_fraction and mean_gene_sd are averages across genes. sd_of_mean_z is the sample SD across specimens of the mean gene-wise z score. Constant rows contribute zero to this diagnostic. It describes joint variation and is not a direct estimate of average pairwise correlation. Actual is the target feature. The other columns give quantiles over 5,000 draws, the number of distinct sampled genes, the maximum appearances of any one gene and the number present in every draw. These final three fields refer to the whole pool and rule, repeated across features. No draw includes a fibroblast marker. Two genes (Entrez 6770 and 255189) occur in every internal draw. One internal position per set was drawn from remaining candidates irrespective of stratum.

The earlier row-order split assigned fully detected genes to six detection bins. It yielded 155/5,000 expansions at or below the programme value. This superseded result is included for transparency in the Discussion and the code supplement under history/. It does not enter S8 or Fig. 2. All current counts use unrounded correlations. They describe the specified pools and fixed dataset and are not permutation P values.

Fig. S1 shows all individual omissions and one joint omission. See the manuscript for legends for Figs. 1–5 and S1.
