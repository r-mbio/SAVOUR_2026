**Table S11. Bitter peptides: grouped 5-fold cross-validation over all bitter data**

| Model | Pooled out-of-fold AUC [95 % CI] | Per-fold AUC | Difference to the SAVOUR sequence model [95 % CI] |
|---|---|---|---|
| mean rank: SAVOUR sequence model, composition RF, fine-tuned ESM-2 | 0.842 [0.818, 0.863] | 0.802 to 0.877 | +0.034 [+0.021, +0.047] |
| composition random forest | 0.837 [0.813, 0.859] | 0.798 to 0.860 | +0.030 [+0.008, +0.051] |
| mean rank: SAVOUR sequence model, composition RF | 0.837 [0.813, 0.859] | 0.796 to 0.871 | +0.029 [+0.018, +0.041] |
| SAVOUR sequence model | 0.808 [0.781, 0.832] | 0.764 to 0.844 | +0.000 [+0.000, +0.000] |
| fine-tuned ESM-2 | 0.803 [0.778, 0.830] | 0.771 to 0.849 | -0.004 [-0.027, +0.018] |
| ESM-2 layer 8 (LR) | 0.803 [0.777, 0.828] | 0.764 to 0.824 | -0.005 [-0.023, +0.014] |

1142 peptides (558 bitter): our bitter table plus the BTP640 and BTP720 files, peptides labelled both ways removed. Folds are groups of peptides linked by shared 5-mers, so no near-duplicate crosses a fold. All models and hyperparameters were fixed before the run; the fine-tuned model chose its epoch on a held-out part of each training fold. SAVOUR sequence model: ESM-2 650M layer 22 + 15 features, logistic regression; ESM-2 layer 8 (LR): ESM-2 layer 8, logistic regression; composition random forest: amino-acid and dipeptide composition; fine-tuned ESM-2: last 6 layers trained end to end; mean rank: average rank of the listed models. xBitterT5 and iBitter-GRE were not retrained on these folds, so they are not in this table.
