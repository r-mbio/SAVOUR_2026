# Does a SMILES representation add accuracy?

Peptides of the 20 standard residues have a SMILES that is a deterministic function of the sequence, so a gain can only come from a different inductive bias. Same similarity-grouped split as the production model (seed 13), regularisation chosen on validation, paired bootstrap on test rows. ChemBERTa embedding used: True.

Example SMILES: `AA` → `C[C@H](N)C(=O)N[C@@H](C)C(=O)O`; `AAA` → `C[C@H](N)C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)O`; `AAAGALR` → `CC(C)C[C@H](NC(=O)[C@H](C)NC(=O)CNC(=O)[C@H](C)NC(=O)[C@H](C)NC(=O)[C@H](C)N)C(=O)N[C@@H](CCCNC(=N)N)C(=O)O`

## kokumi (test positives 38, random-fragment negatives 509, benchmark negatives 0)

| Method | AUC vs random fragments [95 % CI] | AP | AUC vs benchmark negatives | Δ AUC taste_v2 − method [95 % CI] |
|---|---|---|---|---|
| taste_v2 | 0.844 [0.76–0.92] | 0.510 | n/a | — |
| esm_lit_lr | 0.844 [0.75–0.92] | 0.510 | n/a | +0.000 [-0.000, +0.001] |
| morgan_lr | 0.798 [0.71–0.88] | 0.387 | n/a | +0.046 [+0.008, +0.089] |
| desc_lr | 0.837 [0.76–0.91] | 0.420 | n/a | +0.006 [-0.035, +0.049] |
| maccs_lr | 0.763 [0.68–0.84] | 0.241 | n/a | +0.081 [+0.011, +0.153] |
| chem_lr | 0.816 [0.73–0.89] | 0.403 | n/a | +0.028 [-0.023, +0.083] |
| esm_lit_chem_lr | 0.853 [0.77–0.93] | 0.513 | n/a | -0.010 [-0.020, +0.000] |
| chemberta_lr | 0.771 [0.67–0.87] | 0.401 | n/a | +0.073 [+0.010, +0.158] |
| morgan_rf | 0.830 [0.75–0.90] | 0.492 | n/a | +0.014 [-0.027, +0.052] |
| chem_rf | 0.823 [0.74–0.90] | 0.456 | n/a | +0.021 [-0.026, +0.074] |
| fusion | 0.847 [0.76–0.92] | 0.505 | n/a | -0.004 [-0.020, +0.013] |

Note: chemistry member chosen on validation: morgan_rf

## umami (test positives 138, random-fragment negatives 509, benchmark negatives 125)

| Method | AUC vs random fragments [95 % CI] | AP | AUC vs benchmark negatives | Δ AUC taste_v2 − method [95 % CI] |
|---|---|---|---|---|
| taste_v2 | 0.781 [0.74–0.83] | 0.549 | 0.765 | — |
| esm_lit_lr | 0.782 [0.74–0.83] | 0.548 | 0.764 | -0.000 [-0.000, +0.000] |
| morgan_lr | 0.751 [0.71–0.79] | 0.489 | 0.726 | +0.031 [-0.001, +0.062] |
| desc_lr | 0.741 [0.70–0.79] | 0.439 | 0.793 | +0.040 [+0.002, +0.080] |
| maccs_lr | 0.680 [0.63–0.73] | 0.387 | 0.661 | +0.103 [+0.055, +0.152] |
| chem_lr | 0.747 [0.70–0.79] | 0.482 | 0.774 | +0.035 [+0.003, +0.066] |
| esm_lit_chem_lr | 0.781 [0.74–0.82] | 0.532 | 0.807 | +0.001 [-0.009, +0.010] |
| chemberta_lr | 0.745 [0.70–0.79] | 0.446 | 0.749 | +0.036 [-0.005, +0.077] |
| morgan_rf | 0.792 [0.75–0.83] | 0.485 | 0.805 | -0.011 [-0.041, +0.021] |
| chem_rf | 0.792 [0.75–0.83] | 0.503 | 0.837 | -0.012 [-0.045, +0.023] |
| fusion | 0.803 [0.76–0.84] | 0.556 | 0.818 | -0.022 [-0.039, -0.004] |

Note: chemistry member chosen on validation: chem_rf

## bitter (test positives 197, random-fragment negatives 509, benchmark negatives 107)

| Method | AUC vs random fragments [95 % CI] | AP | AUC vs benchmark negatives | Δ AUC taste_v2 − method [95 % CI] |
|---|---|---|---|---|
| taste_v2 | 0.908 [0.88–0.93] | 0.833 | 0.751 | — |
| esm_lit_lr | 0.908 [0.88–0.93] | 0.833 | 0.751 | +0.000 [+0.000, +0.000] |
| morgan_lr | 0.924 [0.90–0.95] | 0.870 | 0.779 | -0.015 [-0.037, +0.007] |
| desc_lr | 0.938 [0.92–0.96] | 0.883 | 0.804 | -0.030 [-0.052, -0.009] |
| maccs_lr | 0.903 [0.87–0.93] | 0.825 | 0.731 | +0.005 [-0.016, +0.027] |
| chem_lr | 0.938 [0.92–0.96] | 0.895 | 0.796 | -0.030 [-0.050, -0.008] |
| esm_lit_chem_lr | 0.933 [0.91–0.95] | 0.868 | 0.766 | -0.025 [-0.037, -0.013] |
| chemberta_lr | 0.927 [0.90–0.95] | 0.867 | 0.789 | -0.018 [-0.042, +0.006] |
| morgan_rf | 0.921 [0.90–0.94] | 0.832 | 0.754 | -0.012 [-0.036, +0.010] |
| chem_rf | 0.913 [0.89–0.93] | 0.816 | 0.715 | -0.005 [-0.028, +0.017] |
| fusion | 0.933 [0.91–0.95] | 0.873 | 0.774 | -0.025 [-0.039, -0.012] |

Note: chemistry member chosen on validation: chemberta_lr

## sweet (test positives 29, random-fragment negatives 509, benchmark negatives 0)

| Method | AUC vs random fragments [95 % CI] | AP | AUC vs benchmark negatives | Δ AUC taste_v2 − method [95 % CI] |
|---|---|---|---|---|
| taste_v2 | 0.784 [0.69–0.86] | 0.226 | n/a | — |
| esm_lit_lr | 0.784 [0.69–0.86] | 0.226 | n/a | -0.000 [-0.001, +0.000] |
| morgan_lr | 0.803 [0.71–0.88] | 0.382 | n/a | -0.019 [-0.091, +0.054] |
| desc_lr | 0.729 [0.63–0.82] | 0.154 | n/a | +0.052 [-0.011, +0.124] |
| maccs_lr | 0.701 [0.60–0.79] | 0.195 | n/a | +0.084 [-0.014, +0.184] |
| chem_lr | 0.806 [0.72–0.88] | 0.381 | n/a | -0.023 [-0.081, +0.044] |
| esm_lit_chem_lr | 0.786 [0.69–0.86] | 0.223 | n/a | -0.002 [-0.019, +0.015] |
| chemberta_lr | 0.787 [0.70–0.87] | 0.208 | n/a | -0.005 [-0.055, +0.046] |
| morgan_rf | 0.781 [0.68–0.87] | 0.194 | n/a | +0.001 [-0.056, +0.062] |
| chem_rf | 0.790 [0.69–0.88] | 0.329 | n/a | -0.009 [-0.075, +0.063] |
| fusion | 0.802 [0.71–0.88] | 0.302 | n/a | -0.019 [-0.056, +0.017] |

Note: chemistry member chosen on validation: chem_rf

## Robustness across 4 other random similarity-grouped splits (sequence reference = retrained ESM-2 + features LR)

| Task | Method | Mean AUC | Mean Δ vs sequence model | Splits where method is better |
|---|---|---|---|---|
| kokumi | esm_lit_lr | 0.844 | +0.000 | 0/4 |
| kokumi | morgan_lr | 0.794 | -0.050 | 0/4 |
| kokumi | desc_lr | 0.826 | -0.017 | 1/4 |
| kokumi | maccs_lr | 0.733 | -0.111 | 0/4 |
| kokumi | chem_lr | 0.803 | -0.041 | 0/4 |
| kokumi | esm_lit_chem_lr | 0.851 | +0.007 | 4/4 |
| kokumi | chemberta_lr | 0.762 | -0.081 | 0/4 |
| kokumi | morgan_rf | 0.829 | -0.014 | 0/4 |
| kokumi | chem_rf | 0.837 | -0.007 | 0/4 |
| kokumi | fusion | 0.841 | -0.003 | 3/4 |
| umami | esm_lit_lr | 0.793 | +0.000 | 0/4 |
| umami | morgan_lr | 0.763 | -0.030 | 0/4 |
| umami | desc_lr | 0.757 | -0.036 | 0/4 |
| umami | maccs_lr | 0.669 | -0.123 | 0/4 |
| umami | chem_lr | 0.762 | -0.031 | 0/4 |
| umami | esm_lit_chem_lr | 0.790 | -0.002 | 1/4 |
| umami | chemberta_lr | 0.759 | -0.033 | 0/4 |
| umami | morgan_rf | 0.788 | -0.005 | 2/4 |
| umami | chem_rf | 0.800 | +0.008 | 3/4 |
| umami | fusion | 0.811 | +0.018 | 4/4 |
| bitter | esm_lit_lr | 0.918 | +0.000 | 0/4 |
| bitter | morgan_lr | 0.921 | +0.003 | 2/4 |
| bitter | desc_lr | 0.936 | +0.018 | 4/4 |
| bitter | maccs_lr | 0.898 | -0.020 | 0/4 |
| bitter | chem_lr | 0.934 | +0.016 | 4/4 |
| bitter | esm_lit_chem_lr | 0.927 | +0.009 | 4/4 |
| bitter | chemberta_lr | 0.924 | +0.005 | 2/4 |
| bitter | morgan_rf | 0.912 | -0.006 | 2/4 |
| bitter | chem_rf | 0.904 | -0.014 | 0/4 |
| bitter | fusion | 0.935 | +0.017 | 4/4 |
| sweet | esm_lit_lr | 0.791 | +0.000 | 0/4 |
| sweet | morgan_lr | 0.793 | +0.003 | 2/4 |
| sweet | desc_lr | 0.739 | -0.051 | 0/4 |
| sweet | maccs_lr | 0.703 | -0.088 | 0/4 |
| sweet | chem_lr | 0.799 | +0.009 | 4/4 |
| sweet | esm_lit_chem_lr | 0.797 | +0.007 | 4/4 |
| sweet | chemberta_lr | 0.790 | -0.001 | 2/4 |
| sweet | morgan_rf | 0.780 | -0.010 | 0/4 |
| sweet | chem_rf | 0.790 | -0.001 | 2/4 |
| sweet | fusion | 0.796 | +0.006 | 3/4 |
