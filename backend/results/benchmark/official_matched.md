# BTP640 test: matched threshold and tuned recipes

AUC [95 % CI]; MCC at each model's own rule; oracle MCC = best threshold on the test file (optimistic, identical treatment for all); paired AUC difference (ours minus theirs) with 95 % CI.

| model | AUC [CI] | MCC own rule | MCC oracle | AUC diff vs xBitterT5 | AUC diff vs iBitter-GRE | selected on training data |
|---|---|---|---|---|---|---|
| iBitter-GRE | 0.975 [0.948, 0.996] | 0.844 | 0.875 | - | - | published |
| xBitterT5-640 | 0.968 [0.934, 0.995] | 0.906 | 0.906 | - | - | published |
| Composition random forest | 0.967 [0.939, 0.989] | 0.782 | 0.814 | -0.001 [-0.022, +0.024] | -0.008 [-0.026, +0.008] | n=500, cv-AUC 0.920 |
| Tuned A: ESM-2 only, LR (layer 8-33) | 0.966 [0.936, 0.990] | 0.816 | 0.859 | -0.001 [-0.025, +0.021] | -0.009 [-0.032, +0.011] | layer 8, C=0.01, cv-AUC 0.908 |
| Tuned B: ESM-2 + composition + features, RBF SVM | 0.962 [0.930, 0.988] | 0.828 | 0.831 | -0.005 [-0.026, +0.012] | -0.013 [-0.037, +0.006] | layer 8, C=1, cv-AUC 0.905 |
| Tuned C: ESM-2 + composition + features, tree stack (GRE-style) | 0.960 [0.928, 0.986] | 0.724 | 0.829 | -0.008 [-0.041, +0.026] | -0.015 [-0.039, +0.005] | layer 22, ET+RF+GB->LR, cv-AUC 0.894 |
| Our recipe (ESM-2 + 15 features, LR; layer 16/22/33) | 0.948 [0.912, 0.977] | 0.676 | 0.773 | -0.020 [-0.054, +0.012] | -0.027 [-0.058, -0.003] | layer 22, C=0.01, cv-AUC 0.897 |
