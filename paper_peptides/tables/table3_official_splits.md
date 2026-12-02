**Table 3. Official benchmark splits of published predictors**

| Task | Method | ACC [95 % CI] | MCC [95 % CI] | AUC [95 % CI] | Sensitivity | Specificity |
|---|---|---|---|---|---|---|
| umami | SAVOUR sequence model (ESM-2 + features, LR) | 0.876 [0.798–0.944] | 0.707 [0.532–0.856] | 0.931 [0.872–0.976] | 0.75 | 0.93 |
| umami | ESM-2 embedding only (LR) | 0.854 [0.775–0.921] | 0.650 [0.463–0.814] | 0.930 [0.869–0.975] | 0.68 | 0.93 |
| umami | 15 physicochemical features (LR) | 0.809 [0.730–0.888] | 0.607 [0.448–0.770] | 0.887 [0.801–0.953] | 0.86 | 0.79 |
| umami | AAC+DPC random forest | 0.854 [0.775–0.921] | 0.682 [0.520–0.827] | 0.939 [0.885–0.978] | 0.86 | 0.85 |
| umami | AAC+DPC SVM | 0.843 [0.764–0.910] | 0.687 [0.535–0.823] | 0.919 [0.861–0.966] | 0.93 | 0.80 |
| umami | SCM-style dipeptide propensity | 0.798 [0.708–0.876] | 0.515 [0.299–0.698] | 0.894 [0.822–0.951] | 0.61 | 0.89 |
| umami | SAVOUR chemistry model (no interval computed) | 0.843 | 0.674 | 0.922 | 0.89 | 0.82 |
| umami | SAVOUR fused model (no interval computed) | 0.865 | 0.736 | 0.933 | 0.96 | 0.82 |
| umami | published: iUmami-SCM (Charoenkwan 2020) | 0.865 | 0.679 | n/r | n/r | n/r |
| bitter | SAVOUR sequence model (ESM-2 + features, LR) | 0.836 [0.773–0.898] | 0.676 [0.549–0.797] | 0.948 [0.911–0.978] | 0.78 | 0.89 |
| bitter | ESM-2 embedding only (LR) | 0.891 [0.836–0.938] | 0.787 [0.683–0.882] | 0.947 [0.910–0.976] | 0.95 | 0.83 |
| bitter | 15 physicochemical features (LR) | 0.750 [0.680–0.821] | 0.521 [0.382–0.660] | 0.830 [0.755–0.898] | 0.61 | 0.89 |
| bitter | AAC+DPC random forest | 0.891 [0.836–0.938] | 0.782 [0.671–0.877] | 0.967 [0.937–0.989] | 0.88 | 0.91 |
| bitter | AAC+DPC SVM | 0.828 [0.758–0.891] | 0.668 [0.540–0.787] | 0.901 [0.841–0.954] | 0.73 | 0.92 |
| bitter | SCM-style dipeptide propensity | 0.812 [0.750–0.875] | 0.636 [0.510–0.759] | 0.889 [0.824–0.946] | 0.72 | 0.91 |
| bitter | SAVOUR chemistry model (no interval computed) | 0.898 | 0.798 | 0.961 | 0.88 | 0.92 |
| bitter | SAVOUR fused model (no interval computed) | 0.898 | 0.798 | 0.963 | 0.92 | 0.88 |
| bitter | published: iBitter-SCM (Charoenkwan 2020) | 0.844 | 0.688 | n/r | n/r | n/r |
| bitter | published: BERT4Bitter (Charoenkwan 2021) | 0.922 | n/r | n/r | n/r | n/r |

Models were trained on the official training file only and evaluated once on the official independent test file; thresholds were chosen on out-of-fold training scores. The SAVOUR fused model (sequence + chemistry) and the chemistry-only model come from a separate run on the same files without bootstrap intervals. Published numbers are quoted from the abstracts of the papers and were produced by the authors' own pipelines (n/r: not reported there). Umami: 112 + / 241 − training, 28 + / 61 − test. Bitter: 256 + / 256 − training, 64 + / 64 − test.
