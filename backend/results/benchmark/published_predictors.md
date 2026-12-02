# Newer published predictors on the official test files

AUC [95 % CI] / MCC, on all test peptides and on the part that shares no 5-mer with the model's own training peptides.

| task | model | share 5-mer with own training | all | no shared 5-mer | shared 5-mer |
|---|---|---|---|---|---|
| bitter | xBitterT5-640 (published weights) | 34% | 0.968 [0.934, 0.995] / MCC 0.906 | 0.961 [0.920, 0.994] / MCC 0.881 (n=84) | 0.966 [0.894, 1.000] / MCC 0.955 (n=44) |
| bitter | iBitter-GRE (authors' stacking code, their features) | 34% | 0.975 [0.948, 0.996] / MCC 0.844 | 0.978 [0.943, 0.998] / MCC 0.840 (n=84) | 0.987 [0.954, 1.000] / MCC 0.872 (n=44) |
| umami | ESM-Umami recipe (ESM-2 8M + stacking) | 27% | 0.891 [0.793, 0.963] / MCC 0.665 | 0.857 [0.746, 0.945] / MCC 0.604 (n=65) | - (n=24) |
