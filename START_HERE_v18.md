# Fixed-membership background analysis
Extract the supplementary folder from Additional file 2 beside code if using GitHub. This supplement adds Table S22 and Figure 2 to the archived v2.0.1 workflow. Earlier guides, figure numbers and checksums refer to the baseline. Run the baseline and matrix-scale workflows first following code/README.md and code/matrix_scale/README.md. The same restricted inputs are required. Use the results directory containing main_scores.tsv and members.tsv with inputs/ as its sibling. MAP is background_map.tsv produced by audit1.py. Work from the extracted root with Python 3.13, numpy, scipy, pandas, matplotlib and Pillow. Choose unused output folders.

    python code/background_v18.py RESULTS MAP . new_results
    python code/figure2.py new_figure

Compare new_results/S22.tsv with supplementary/S22.tsv. Figure 2 uses the distributed S15 and S22 tables and can run independently. For the submitted TIFF use RGB, LZW and 600 dpi. The original plots.R outputs 1, 4, 2, 3 and 5 correspond respectively to manuscript Figures 1, 3, 4, 5 and S3. S1 and S2 retain their labels.

## S22
Each row gives a Spearman correlation or a core minus programme contrast (delta). Zero in members denotes a derived contrast. Full refers to 302 programme genes. Parent304 connects S22 to S19, excluding the strict design where two members are unavailable. EMT_clean and ECM_clean exclude marker genes. All, Variable, Shared and Strict denote full Xena, variable Xena, common variable and strictly mapped common variable backgrounds in Xena order. Changes subtract All within metric. Low and high are pointwise percentile limits across 5,000 patient draws with seed 20261221. The reference uses the same eight markers throughout. Checks compare three sample scores per design against cumulative curves and 20 draws per metric against direct rank calculations. No patient data are included.
