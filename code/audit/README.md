Optional independent GEO verification after a full replay. In the new replay directory containing inputs and results, use absolute paths to these additional scripts.

    python /path/to/audit/probe_matrix.py results
    Rscript --vanilla /path/to/audit/external_check.R results

Run once in a fresh replay directory. The first step exports the two log matrices from probe data. The second independently aggregates each GEO matrix in R and uses the frozen background and membership, then compares native GSVA scores and ranks and tests native GSVA with the same log matrices as Python. The independent GSE65904 aggregation changes log expression by up to 1.78e-15. Two scores differ by up to 0.00402 on the unnormalised scale, without changes to ranks. See geo_rank_check.tsv. The test requires identical ranks, aligned marker means and equivalent GSVA scores on identical expression input. Additional matrix exports remain local.
