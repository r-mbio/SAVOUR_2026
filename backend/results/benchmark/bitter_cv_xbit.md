# Bitter grouped CV: our models vs xBitterT5 retrained on the same folds

| model | pooled AUC [CI] | per-fold AUC | AUC difference to xBitterT5 (this model minus xBitterT5) |
|---|---|---|---|
| ensemble | 0.842 [0.818, 0.863] | 0.802-0.877 | +0.017 [-0.005, +0.039] |
| comp_rf | 0.837 [0.813, 0.859] | 0.798-0.860 | +0.013 [-0.010, +0.036] |
| ensemble_light | 0.837 [0.813, 0.859] | 0.796-0.871 | +0.013 [-0.009, +0.035] |
| xBitterT5 (retrained on these folds) | 0.824 [0.799, 0.849] | 0.790-0.861 | +0.000 [+0.000, +0.000] |
| recipe | 0.808 [0.781, 0.832] | 0.764-0.844 | -0.017 [-0.043, +0.009] |
| finetune | 0.803 [0.778, 0.830] | 0.771-0.849 | -0.021 [-0.047, +0.006] |
| esm_l8 | 0.803 [0.777, 0.828] | 0.764-0.824 | -0.021 [-0.045, +0.003] |
