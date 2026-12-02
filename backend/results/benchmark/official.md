# Official benchmark splits (iUmami-SCM UMP442, iBitter-SCM BTP640)

Models are trained on the official training file only and evaluated once on the official independent test file; thresholds are chosen on out-of-fold training scores. Published numbers are quoted from the papers' abstracts and were produced by the authors' pipelines.

## umami: train 112 + / 241 −, independent test 28 + / 61 −
(identical sequences shared between train and test: 1; label conflicts within a split: 0)

| Method | ACC [95 % CI] | MCC [95 % CI] | AUC [95 % CI] | Sn | Sp | selected on training data |
|---|---|---|---|---|---|---|
| taste_v2 recipe (ESM-2 + features, LR) | 0.876 [0.798–0.944] | 0.707 [0.532–0.856] | 0.931 [0.872–0.976] | 0.75 | 0.93 | layer 33, C=0.001, cv-AUC 0.925 |
| AAC+DPC SVM | 0.843 [0.764–0.910] | 0.687 [0.535–0.823] | 0.919 [0.861–0.966] | 0.93 | 0.80 | C=1 cv-AUC 0.898 |
| AAC+DPC random forest | 0.854 [0.775–0.921] | 0.682 [0.520–0.827] | 0.939 [0.885–0.978] | 0.86 | 0.85 | cv-AUC 0.931 |
| ESM-2 embedding only (LR) | 0.854 [0.775–0.921] | 0.650 [0.463–0.814] | 0.930 [0.869–0.975] | 0.68 | 0.93 | C=0.001 cv-AUC 0.925 |
| 15 physicochemical features (LR) | 0.809 [0.730–0.888] | 0.607 [0.448–0.770] | 0.887 [0.801–0.953] | 0.86 | 0.79 | C=0.1 cv-AUC 0.910 |
| SCM-style dipeptide propensity | 0.798 [0.708–0.876] | 0.515 [0.299–0.698] | 0.894 [0.822–0.951] | 0.61 | 0.89 | cv-AUC 0.895 |
| *published: iUmami-SCM (Charoenkwan 2020)* | 0.865 | 0.679 | — | — | — | independent test, abstract |

## bitter: train 256 + / 256 −, independent test 64 + / 64 −
(identical sequences shared between train and test: 0; label conflicts within a split: 0)

| Method | ACC [95 % CI] | MCC [95 % CI] | AUC [95 % CI] | Sn | Sp | selected on training data |
|---|---|---|---|---|---|---|
| ESM-2 embedding only (LR) | 0.891 [0.836–0.938] | 0.787 [0.683–0.882] | 0.947 [0.910–0.976] | 0.95 | 0.83 | C=0.01 cv-AUC 0.895 |
| AAC+DPC random forest | 0.891 [0.836–0.938] | 0.782 [0.671–0.877] | 0.967 [0.937–0.989] | 0.88 | 0.91 | cv-AUC 0.920 |
| taste_v2 recipe (ESM-2 + features, LR) | 0.836 [0.773–0.898] | 0.676 [0.549–0.797] | 0.948 [0.911–0.978] | 0.78 | 0.89 | layer 22, C=0.01, cv-AUC 0.897 |
| AAC+DPC SVM | 0.828 [0.758–0.891] | 0.668 [0.540–0.787] | 0.901 [0.841–0.954] | 0.73 | 0.92 | C=10 cv-AUC 0.818 |
| SCM-style dipeptide propensity | 0.812 [0.750–0.875] | 0.636 [0.510–0.759] | 0.889 [0.824–0.946] | 0.72 | 0.91 | cv-AUC 0.829 |
| 15 physicochemical features (LR) | 0.750 [0.680–0.821] | 0.521 [0.382–0.660] | 0.830 [0.755–0.898] | 0.61 | 0.89 | C=1 cv-AUC 0.795 |
| *published: iBitter-SCM (Charoenkwan 2020)* | 0.844 | 0.688 | — | — | — | independent test, abstract |
| *published: BERT4Bitter (Charoenkwan 2021)* | 0.922 | not reported | — | — | — | independent test, abstract |
