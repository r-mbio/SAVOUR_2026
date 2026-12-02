# BTP720 test (second official benchmark): replication

AUC [95 % CI]; MCC at each model's own rule; oracle MCC = best threshold on the test file (optimistic, identical treatment for all); paired AUC difference (ours minus theirs) with 95 % CI.

| model | AUC [CI] | MCC own rule | MCC oracle | AUC diff vs xBitterT5-720 | selected on training data |
|---|---|---|---|---|---|
| xBitterT5-720 | 0.980 [0.959, 0.995] | 0.879 | 0.894 | - | published |
| Composition random forest | 0.966 [0.936, 0.989] | 0.870 | 0.882 | -0.014 [-0.041, +0.006] | n=500, cv-AUC 0.914 |
| Tuned C: ESM-2 + composition + features, tree stack (GRE-style) | 0.958 [0.926, 0.983] | 0.770 | 0.806 | -0.022 [-0.048, -0.001] | layer 22, ET+RF+GB->LR, cv-AUC 0.914 |
| Our recipe (ESM-2 + 15 features, LR; layer 16/22/33) | 0.956 [0.920, 0.986] | 0.848 | 0.849 | -0.024 [-0.055, +0.003] | layer 16, C=0.01, cv-AUC 0.917 |
| Tuned A: ESM-2 only, LR (layer 8-33) | 0.956 [0.923, 0.982] | 0.770 | 0.820 | -0.024 [-0.047, -0.005] | layer 8, C=0.01, cv-AUC 0.916 |
| Tuned B: ESM-2 + composition + features, RBF SVM | 0.954 [0.920, 0.982] | 0.738 | 0.773 | -0.026 [-0.055, -0.001] | layer 28, C=1, cv-AUC 0.911 |
