**Table S12. AUC against similarity to the training peptides, official bitter test files**

| Test file | Subset | n | SAVOUR sequence model | Tuned ESM-2 only (LR) | Composition random forest | xBitterT5 | iBitter-GRE | Nearest-neighbour (no learning) |
|---|---|---|---|---|---|---|---|---|
| BTP640 test | low identity | 67 | 0.910 [0.84, 0.96] | 0.951 [0.90, 0.99] | 0.932 [0.87, 0.98] | 0.952 [0.90, 0.99] | 0.967 [0.92, 1.00] | 0.632 [0.50, 0.75] |
| BTP640 test | middle | 21 | 0.981 [0.91, 1.00] | 0.952 [0.82, 1.00] | 0.952 [0.82, 1.00] | 0.962 [0.85, 1.00] | 0.962 [0.85, 1.00] | 0.938 [0.78, 1.00] |
| BTP640 test | high identity | 40 | 0.982 [0.94, 1.00] | 0.992 [0.97, 1.00] | 1.000 [1.00, 1.00] | 1.000 [1.00, 1.00] | 1.000 [1.00, 1.00] | 0.996 [0.98, 1.00] |
| BTP640 test | no shared 3-mer | 38 | 0.917 [0.81, 0.98] | 0.964 [0.90, 1.00] | 0.911 [0.81, 0.98] | 0.958 [0.88, 1.00] | 0.950 [0.86, 1.00] | 0.646 [0.49, 0.81] |
| BTP640 test | no shared 4-mer | 74 | 0.933 [0.88, 0.98] | 0.974 [0.94, 1.00] | 0.953 [0.90, 0.99] | 0.970 [0.93, 1.00] | 0.973 [0.93, 1.00] | 0.713 [0.61, 0.82] |
| BTP640 test | no shared 5-mer | 84 | 0.936 [0.89, 0.98] | 0.965 [0.92, 0.99] | 0.957 [0.92, 0.99] | 0.961 [0.92, 0.99] | 0.978 [0.95, 1.00] | 0.748 [0.65, 0.84] |
| BTP640 test | all | 128 | 0.948 [0.91, 0.98] | 0.966 [0.94, 0.99] | 0.967 [0.94, 0.99] | 0.968 [0.94, 0.99] | 0.975 [0.95, 1.00] | 0.858 [0.79, 0.92] |
| BTP720 test | low identity | 86 | 0.921 [0.85, 0.98] | 0.921 [0.85, 0.97] | 0.916 [0.84, 0.97] | 0.950 [0.90, 0.99] | - | 0.794 [0.70, 0.88] |
| BTP720 test | middle | 20 | 0.964 [0.84, 1.00] | 0.976 [0.89, 1.00] | 1.000 [1.00, 1.00] | 1.000 [1.00, 1.00] | - | 0.887 [0.62, 1.00] |
| BTP720 test | high identity | 38 | 0.987 [0.95, 1.00] | 0.987 [0.95, 1.00] | 1.000 [1.00, 1.00] | 1.000 [1.00, 1.00] | - | 1.000 [1.00, 1.00] |
| BTP720 test | no shared 3-mer | 54 | 0.957 [0.88, 1.00] | 0.952 [0.88, 0.99] | 0.949 [0.88, 0.99] | 0.961 [0.90, 1.00] | - | 0.818 [0.71, 0.91] |
| BTP720 test | no shared 4-mer | 100 | 0.943 [0.88, 0.99] | 0.947 [0.90, 0.98] | 0.953 [0.91, 0.98] | 0.965 [0.93, 0.99] | - | 0.839 [0.76, 0.91] |
| BTP720 test | no shared 5-mer | 113 | 0.945 [0.90, 0.98] | 0.946 [0.90, 0.98] | 0.948 [0.90, 0.98] | 0.968 [0.93, 0.99] | - | 0.870 [0.80, 0.93] |
| BTP720 test | all | 144 | 0.956 [0.92, 0.99] | 0.956 [0.92, 0.98] | 0.966 [0.93, 0.99] | 0.980 [0.96, 0.99] | - | 0.920 [0.87, 0.96] |

Each test peptide's highest sequence identity to any training peptide of the same file (1 minus normalised Levenshtein distance) was computed; the peptides were split into three equal-size bins of it, and into subsets that share no 3-, 4- or 5-mer with the training peptides. The nearest-neighbour baseline predicts a peptide's label from its most similar training peptide and learns nothing; its AUC measures how much of the file is explained by similarity alone. Our models are trained on the same official training file; xBitterT5 uses the published weights of the matching benchmark (640 or 720); iBitter-GRE is the authors' stacking code on their feature files (BTP640 only). 95 % bootstrap intervals; bins hold 20 to 90 peptides, so intervals are wide.
