**Table S8. Newer published predictors on the official test files**

| Task | Model | How it was run | Test peptides sharing a 5-mer with own training | AUC all [95 % CI] | AUC no shared 5-mer [95 % CI] | MCC all | ACC all |
|---|---|---|---|---|---|---|---|
| bitter | xBitterT5-640 (published weights) | published weights, authors' inference code | 34% | 0.968 [0.934, 0.995] | 0.961 [0.920, 0.994] (n=84) | 0.906 | 0.953 |
| bitter | iBitter-GRE (authors' stacking code, their features) | retrained from authors' code and feature files | 34% | 0.975 [0.948, 0.996] | 0.978 [0.943, 0.998] (n=84) | 0.844 | 0.922 |
| umami | ESM-Umami (ESM-2 8M + stacking; re-implementation) | re-implemented from the authors' training script on their table | 27% | 0.891 [0.793, 0.963] | 0.857 [0.746, 0.945] (n=65) | 0.665 | 0.854 |

Official independent test files: BTP640 test (128 peptides) for bitter and UMP442 test (89 peptides) for umami. xBitterT5 was run with the authors' published weights; iBitter-GRE was retrained from the authors' code and published feature files; ESM-Umami was re-implemented from the authors' training script because no trained model is released (the pickle was not loaded). MCC and ACC use each model's own 0.5 decision rule; nothing was tuned on the test set. UmamiCPM was not run (its inputs are the outputs of four other predictors) and web-server-only predictors (iUP-BERT, UMPred-FRL, BERT4Bitter, iUmami-DRLF) were not queried. Intervals are 95 % bootstrap over test peptides and are wide.
