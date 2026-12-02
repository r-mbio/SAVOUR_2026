**Table S13. Bitter grouped cross-validation: our models and xBitterT5 retrained on the same folds**

| Model | Pooled out-of-fold AUC [95 % CI] | Per-fold AUC | Difference to xBitterT5 (this model minus xBitterT5) [95 % CI] |
|---|---|---|---|
| mean rank: SAVOUR sequence model, composition RF, fine-tuned ESM-2 | 0.842 [0.818, 0.863] | 0.802 to 0.877 | +0.017 [-0.005, +0.039] |
| composition random forest | 0.837 [0.813, 0.859] | 0.798 to 0.860 | +0.013 [-0.010, +0.036] |
| mean rank: SAVOUR sequence model, composition RF | 0.837 [0.813, 0.859] | 0.796 to 0.871 | +0.013 [-0.009, +0.035] |
| xBitterT5 (retrained on these folds) | 0.824 [0.799, 0.849] | 0.790 to 0.861 | - |
| SAVOUR sequence model | 0.808 [0.781, 0.832] | 0.764 to 0.844 | -0.017 [-0.043, +0.009] |
| fine-tuned ESM-2 | 0.803 [0.778, 0.830] | 0.771 to 0.849 | -0.021 [-0.047, +0.006] |
| ESM-2 layer 8 (LR) | 0.803 [0.777, 0.828] | 0.764 to 0.824 | -0.021 [-0.045, +0.003] |

Same peptides and folds as Table S11. xBitterT5 was retrained from the authors' code on each training part with their settings (BioT5+ large, sequence and SELFIES input, last three decoder blocks, learning rate 5e-4, batch 8, 50 epochs) and the model after the last epoch scored the held-out fold; nothing was tuned on the held-out folds, for any model. The paired differences are bootstrap (2000 resamples). iBitter-GRE was not retrained on these folds.
