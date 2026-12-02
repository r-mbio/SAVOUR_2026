**Table S9. BTP640 test: matched threshold and models tuned on the training file only**

| Model | AUC [95 % CI] | MCC, own decision rule | MCC, best threshold on the test file | AUC difference to xBitterT5 (ours minus theirs) | AUC difference to iBitter-GRE | Chosen on the training file |
|---|---|---|---|---|---|---|
| iBitter-GRE | 0.975 [0.948, 0.996] | 0.844 | 0.875 | - | - | published |
| xBitterT5-640 | 0.968 [0.934, 0.995] | 0.906 | 0.906 | - | - | published |
| Composition random forest | 0.967 [0.939, 0.989] | 0.782 | 0.814 | -0.001 [-0.022, +0.024] | -0.008 [-0.026, +0.008] | n=500, cv-AUC 0.920 |
| Tuned A: ESM-2 only, LR (layer 8-33) | 0.966 [0.936, 0.990] | 0.816 | 0.859 | -0.001 [-0.025, +0.021] | -0.009 [-0.032, +0.011] | layer 8, C=0.01, cv-AUC 0.908 |
| Tuned B: ESM-2 + composition + features, RBF SVM | 0.962 [0.930, 0.988] | 0.828 | 0.831 | -0.005 [-0.026, +0.012] | -0.013 [-0.037, +0.006] | layer 8, C=1, cv-AUC 0.905 |
| Tuned C: ESM-2 + composition + features, tree stack (GRE-style) | 0.960 [0.928, 0.986] | 0.724 | 0.829 | -0.008 [-0.041, +0.026] | -0.015 [-0.039, +0.005] | layer 22, ET+RF+GB->LR, cv-AUC 0.894 |
| SAVOUR sequence model (ESM-2 + 15 features, LR; layer 16/22/33) | 0.948 [0.912, 0.977] | 0.676 | 0.773 | -0.020 [-0.054, +0.012] | -0.027 [-0.058, -0.003] | layer 22, C=0.01, cv-AUC 0.897 |

All our models were trained on the official BTP640 training file (512 peptides) only; layer, head and regularisation were chosen by 5-fold cross-validation AUC on that file and the test file (128 peptides) was scored once. 'Own decision rule': ours, the threshold maximising MCC on out-of-fold training scores; published models, their 0.5 rule. 'Best threshold on the test file' is the largest MCC over all thresholds on the test labels; it is an optimistic upper bound computed identically for every model, to remove the effect of the cut-off, and is not an achievable accuracy. Differences are paired bootstrap (2000 resamples).
