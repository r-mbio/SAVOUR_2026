**Table 5. Does a chemical (SMILES) representation add accuracy? Internal split, AUC vs random fragments**

| Task | Model | AUC [95 % CI] | Δ AUC (SAVOUR model − model) [95 % CI] |
|---|---|---|---|
| kokumi | SAVOUR model | 0.84 [0.76–0.92] | — |
| kokumi | ESM-2 + 15 features (LR) | 0.84 [0.75–0.92] | 0.000 [-0.000–0.001] |
| kokumi | Morgan fingerprint (LR) | 0.80 [0.71–0.88] | 0.046 [0.008–0.089] |
| kokumi | RDKit descriptors (LR) | 0.84 [0.76–0.91] | 0.006 [-0.035–0.049] |
| kokumi | MACCS keys (LR) | 0.76 [0.68–0.84] | 0.081 [0.011–0.153] |
| kokumi | chemistry features combined (LR) | 0.82 [0.73–0.89] | 0.028 [-0.023–0.083] |
| kokumi | ESM-2 + 15 features + chemistry (LR) | 0.85 [0.77–0.93] | -0.010 [-0.020–0.000] |
| kokumi | ChemBERTa embedding (LR) | 0.77 [0.67–0.87] | 0.073 [0.010–0.158] |
| kokumi | Morgan fingerprint (RF) | 0.83 [0.75–0.90] | 0.014 [-0.027–0.052] |
| kokumi | chemistry features combined (RF) | 0.82 [0.74–0.90] | 0.021 [-0.026–0.074] |
| kokumi | SAVOUR sequence model + Morgan RF (fusion) | 0.85 [0.76–0.92] | -0.004 [-0.020–0.013] |
| umami | SAVOUR model | 0.78 [0.74–0.83] | — |
| umami | ESM-2 + 15 features (LR) | 0.78 [0.74–0.83] | -0.000 [-0.000–0.000] |
| umami | Morgan fingerprint (LR) | 0.75 [0.71–0.79] | 0.031 [-0.001–0.062] |
| umami | RDKit descriptors (LR) | 0.74 [0.70–0.79] | 0.040 [0.002–0.080] |
| umami | MACCS keys (LR) | 0.68 [0.63–0.73] | 0.103 [0.055–0.152] |
| umami | chemistry features combined (LR) | 0.75 [0.70–0.79] | 0.035 [0.003–0.066] |
| umami | ESM-2 + 15 features + chemistry (LR) | 0.78 [0.74–0.82] | 0.001 [-0.009–0.010] |
| umami | ChemBERTa embedding (LR) | 0.75 [0.70–0.79] | 0.036 [-0.005–0.077] |
| umami | Morgan fingerprint (RF) | 0.79 [0.75–0.83] | -0.011 [-0.041–0.021] |
| umami | chemistry features combined (RF) | 0.79 [0.75–0.83] | -0.012 [-0.045–0.023] |
| umami | SAVOUR sequence model + chemistry RF (fusion) | 0.80 [0.76–0.84] | -0.022 [-0.039–-0.004] |
| bitter | SAVOUR model | 0.91 [0.88–0.93] | — |
| bitter | ESM-2 + 15 features (LR) | 0.91 [0.88–0.93] | 0.000 [0.000–0.000] |
| bitter | Morgan fingerprint (LR) | 0.92 [0.90–0.95] | -0.015 [-0.037–0.007] |
| bitter | RDKit descriptors (LR) | 0.94 [0.92–0.96] | -0.030 [-0.052–-0.009] |
| bitter | MACCS keys (LR) | 0.90 [0.87–0.93] | 0.005 [-0.016–0.027] |
| bitter | chemistry features combined (LR) | 0.94 [0.92–0.96] | -0.030 [-0.050–-0.008] |
| bitter | ESM-2 + 15 features + chemistry (LR) | 0.93 [0.91–0.95] | -0.025 [-0.037–-0.013] |
| bitter | ChemBERTa embedding (LR) | 0.93 [0.90–0.95] | -0.018 [-0.042–0.006] |
| bitter | Morgan fingerprint (RF) | 0.92 [0.90–0.94] | -0.012 [-0.036–0.010] |
| bitter | chemistry features combined (RF) | 0.91 [0.89–0.93] | -0.005 [-0.028–0.017] |
| bitter | SAVOUR sequence model + ChemBERTa (fusion) | 0.93 [0.91–0.95] | -0.025 [-0.039–-0.012] |
| sweet | SAVOUR model | 0.78 [0.69–0.86] | — |
| sweet | ESM-2 + 15 features (LR) | 0.78 [0.69–0.86] | -0.000 [-0.001–0.000] |
| sweet | Morgan fingerprint (LR) | 0.80 [0.71–0.88] | -0.019 [-0.091–0.054] |
| sweet | RDKit descriptors (LR) | 0.73 [0.63–0.82] | 0.052 [-0.011–0.124] |
| sweet | MACCS keys (LR) | 0.70 [0.60–0.79] | 0.084 [-0.014–0.184] |
| sweet | chemistry features combined (LR) | 0.81 [0.72–0.88] | -0.023 [-0.081–0.044] |
| sweet | ESM-2 + 15 features + chemistry (LR) | 0.79 [0.69–0.86] | -0.002 [-0.019–0.015] |
| sweet | ChemBERTa embedding (LR) | 0.79 [0.70–0.87] | -0.005 [-0.055–0.046] |
| sweet | Morgan fingerprint (RF) | 0.78 [0.68–0.87] | 0.001 [-0.056–0.062] |
| sweet | chemistry features combined (RF) | 0.79 [0.69–0.88] | -0.009 [-0.075–0.063] |
| sweet | SAVOUR sequence model + chemistry RF (fusion) | 0.80 [0.71–0.88] | -0.019 [-0.056–0.017] |

A peptide's SMILES is a deterministic function of its sequence, so any gain can only come from a different inductive bias. Same similarity-grouped split as the SAVOUR model.
