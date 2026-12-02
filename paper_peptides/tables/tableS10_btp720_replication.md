**Table S10. Replication on a second official bitter benchmark (BTP720)**

| Model | AUC [95 % CI] | MCC, own decision rule | MCC, best threshold on the test file | AUC difference to xBitterT5-720 (ours minus theirs) | Chosen on the training file |
|---|---|---|---|---|---|
| xBitterT5-720 | 0.980 [0.959, 0.995] | 0.879 | 0.894 | - | published |
| Composition random forest | 0.966 [0.936, 0.989] | 0.870 | 0.882 | -0.014 [-0.041, +0.006] | n=500, cv-AUC 0.914 |
| Tuned C: ESM-2 + composition + features, tree stack (GRE-style) | 0.958 [0.926, 0.983] | 0.770 | 0.806 | -0.022 [-0.048, -0.001] | layer 22, ET+RF+GB->LR, cv-AUC 0.914 |
| SAVOUR sequence model (ESM-2 + 15 features, LR; layer 16/22/33) | 0.956 [0.920, 0.986] | 0.848 | 0.849 | -0.024 [-0.055, +0.003] | layer 16, C=0.01, cv-AUC 0.917 |
| Tuned A: ESM-2 only, LR (layer 8-33) | 0.956 [0.923, 0.982] | 0.770 | 0.820 | -0.024 [-0.047, -0.005] | layer 8, C=0.01, cv-AUC 0.916 |
| Tuned B: ESM-2 + composition + features, RBF SVM | 0.954 [0.920, 0.982] | 0.738 | 0.773 | -0.026 [-0.055, -0.001] | layer 28, C=1, cv-AUC 0.911 |

BTP720 (576 training, 144 test peptides; 72 bitter in each of train and test halves as released) was not used for any choice before this run. The candidate set was fixed on BTP640 (Table S9) and nothing was changed afterwards; every candidate was trained on the BTP720 training file only, chosen by 5-fold cross-validation AUC on it, and the test file was scored once. xBitterT5-720 is the authors' published weights. 22% of the test peptides share a 5-mer with the training peptides. The best-threshold MCC uses the test labels and is optimistic (identical treatment for all).
