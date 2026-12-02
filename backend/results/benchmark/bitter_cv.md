# Bitter: grouped 5-fold cross-validation over all bitter data

1142 peptides (558 bitter). Pooled out-of-fold AUC [95 % bootstrap CI], mean per-fold AUC, paired AUC difference to the production recipe.

| model | pooled AUC [CI] | per-fold AUC (min-max) | diff vs recipe [CI] |
|---|---|---|---|
| ensemble | 0.842 [0.818, 0.863] | 0.802-0.877 | +0.034 [+0.021, +0.047] |
| comp_rf | 0.837 [0.813, 0.859] | 0.798-0.860 | +0.030 [+0.008, +0.051] |
| ensemble_light | 0.837 [0.813, 0.859] | 0.796-0.871 | +0.029 [+0.018, +0.041] |
| recipe | 0.808 [0.781, 0.832] | 0.764-0.844 | +0.000 [+0.000, +0.000] |
| finetune | 0.803 [0.778, 0.830] | 0.771-0.849 | -0.004 [-0.027, +0.018] |
| esm_l8 | 0.803 [0.777, 0.828] | 0.764-0.824 | -0.005 [-0.023, +0.014] |
