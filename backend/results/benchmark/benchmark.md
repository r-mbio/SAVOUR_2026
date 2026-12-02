# Benchmark of taste_v2 against published method families (same split)

Baselines are re-implementations of published method families retrained on the identical split, not the published web servers. SCM is without the GA tuning of the original; differences vs the original tools may exist.

Split rows: {'train': 3404, 'val': 766, 'test': 930}. Metrics on the held-out similarity-grouped test split; 95 % bootstrap intervals over test rows (1000 resamples).

## kokumi (test positives 38, random-fragment negatives 510, benchmark negatives 0)

| Method | AUC vs random fragments | AP vs random fragments | AUC vs benchmark negatives | Δ AUC (taste_v2 − method) [95 % CI] |
|---|---|---|---|---|
| taste_v2 (ESM-2 + features, production) | 0.84 [0.76–0.91] | 0.49 [0.32–0.65] | n/a | — |
| ESM-2 + features (retrained LR) | 0.83 [0.74–0.91] | 0.45 [0.29–0.62] | n/a | +0.008 [-0.019, +0.032] |
| ESM-2 embedding only | 0.83 [0.74–0.91] | 0.45 [0.29–0.62] | n/a | +0.009 [-0.018, +0.032] |
| 15 physicochemical features (LR) | 0.73 [0.64–0.83] | 0.29 [0.18–0.47] | n/a | +0.109 [+0.033, +0.190] |
| best single physicochemical feature | 0.69 [0.59–0.78] | 0.21 [0.11–0.33] | n/a | +0.151 [+0.072, +0.230] |
| SCM-style dipeptide propensity | 0.68 [0.57–0.78] | 0.32 [0.18–0.47] | n/a | +0.166 [+0.066, +0.275] |
| AAC+DPC random forest | 0.79 [0.69–0.87] | 0.44 [0.28–0.59] | n/a | +0.055 [+0.012, +0.101] |
| AAC+DPC SVM | 0.72 [0.62–0.81] | 0.27 [0.15–0.42] | n/a | +0.121 [+0.050, +0.205] |
| ablation: no random-fragment negatives | 0.67 [0.56–0.78] | 0.26 [0.15–0.42] | n/a | +0.168 [+0.093, +0.248] |
| ablation: benchmark negatives down-weighted | 0.83 [0.74–0.91] | 0.45 [0.29–0.62] | n/a | +0.008 [-0.019, +0.032] |

## umami (test positives 139, random-fragment negatives 510, benchmark negatives 125)

| Method | AUC vs random fragments | AP vs random fragments | AUC vs benchmark negatives | Δ AUC (taste_v2 − method) [95 % CI] |
|---|---|---|---|---|
| taste_v2 (ESM-2 + features, production) | 0.79 [0.75–0.83] | 0.51 [0.43–0.60] | 0.80 [0.75–0.85] | — |
| ESM-2 + features (retrained LR) | 0.77 [0.73–0.81] | 0.46 [0.39–0.56] | 0.75 [0.69–0.81] | +0.024 [+0.007, +0.041] |
| ESM-2 embedding only | 0.77 [0.72–0.81] | 0.46 [0.38–0.56] | 0.75 [0.69–0.80] | +0.024 [+0.006, +0.041] |
| 15 physicochemical features (LR) | 0.73 [0.68–0.78] | 0.43 [0.35–0.52] | 0.76 [0.70–0.82] | +0.064 [+0.034, +0.094] |
| best single physicochemical feature | 0.70 [0.65–0.75] | 0.38 [0.31–0.46] | 0.84 [0.80–0.88] | +0.092 [+0.060, +0.126] |
| SCM-style dipeptide propensity | 0.75 [0.70–0.79] | 0.43 [0.36–0.52] | 0.82 [0.77–0.86] | +0.043 [+0.012, +0.073] |
| AAC+DPC random forest | 0.78 [0.74–0.82] | 0.46 [0.38–0.56] | 0.82 [0.77–0.87] | +0.012 [-0.013, +0.037] |
| AAC+DPC SVM | 0.75 [0.71–0.79] | 0.43 [0.36–0.52] | 0.71 [0.65–0.77] | +0.043 [+0.008, +0.080] |
| ablation: no random-fragment negatives | 0.63 [0.58–0.68] | 0.31 [0.25–0.39] | 0.90 [0.86–0.94] | +0.164 [+0.120, +0.210] |
| ablation: benchmark negatives down-weighted | 0.77 [0.73–0.82] | 0.47 [0.39–0.56] | 0.73 [0.67–0.79] | +0.021 [+0.004, +0.037] |

## bitter (test positives 200, random-fragment negatives 510, benchmark negatives 107)

| Method | AUC vs random fragments | AP vs random fragments | AUC vs benchmark negatives | Δ AUC (taste_v2 − method) [95 % CI] |
|---|---|---|---|---|
| taste_v2 (ESM-2 + features, production) | 0.94 [0.91–0.96] | 0.88 [0.85–0.92] | 0.80 [0.75–0.85] | — |
| ESM-2 + features (retrained LR) | 0.91 [0.88–0.93] | 0.83 [0.78–0.87] | 0.75 [0.69–0.80] | +0.031 [+0.017, +0.044] |
| ESM-2 embedding only | 0.90 [0.88–0.93] | 0.83 [0.78–0.87] | 0.75 [0.69–0.80] | +0.031 [+0.018, +0.045] |
| 15 physicochemical features (LR) | 0.85 [0.82–0.88] | 0.70 [0.63–0.77] | 0.68 [0.62–0.75] | +0.087 [+0.064, +0.112] |
| best single physicochemical feature | 0.75 [0.71–0.78] | 0.45 [0.39–0.51] | 0.68 [0.61–0.74] | +0.192 [+0.157, +0.226] |
| SCM-style dipeptide propensity | 0.87 [0.84–0.90] | 0.80 [0.74–0.84] | 0.80 [0.75–0.85] | +0.065 [+0.039, +0.092] |
| AAC+DPC random forest | 0.91 [0.89–0.94] | 0.84 [0.79–0.88] | 0.79 [0.74–0.84] | +0.022 [+0.007, +0.037] |
| AAC+DPC SVM | 0.86 [0.82–0.89] | 0.78 [0.73–0.83] | 0.81 [0.76–0.85] | +0.077 [+0.050, +0.107] |
| ablation: no random-fragment negatives | 0.79 [0.75–0.82] | 0.63 [0.57–0.70] | 0.76 [0.71–0.81] | +0.146 [+0.119, +0.178] |
| ablation: benchmark negatives down-weighted | 0.91 [0.88–0.93] | 0.83 [0.79–0.87] | 0.74 [0.68–0.80] | +0.028 [+0.015, +0.041] |

## sweet (test positives 30, random-fragment negatives 510, benchmark negatives 0)

| Method | AUC vs random fragments | AP vs random fragments | AUC vs benchmark negatives | Δ AUC (taste_v2 − method) [95 % CI] |
|---|---|---|---|---|
| taste_v2 (ESM-2 + features, production) | 0.75 [0.66–0.83] | 0.21 [0.11–0.38] | n/a | — |
| ESM-2 + features (retrained LR) | 0.78 [0.69–0.85] | 0.23 [0.12–0.38] | n/a | -0.022 [-0.063, +0.009] |
| ESM-2 embedding only | 0.78 [0.69–0.85] | 0.23 [0.12–0.38] | n/a | -0.021 [-0.062, +0.011] |
| 15 physicochemical features (LR) | 0.71 [0.60–0.80] | 0.15 [0.08–0.28] | n/a | +0.046 [-0.016, +0.111] |
| best single physicochemical feature | 0.69 [0.60–0.77] | 0.10 [0.06–0.18] | n/a | +0.066 [-0.029, +0.159] |
| SCM-style dipeptide propensity | 0.56 [0.44–0.66] | 0.09 [0.05–0.17] | n/a | +0.194 [+0.071, +0.307] |
| AAC+DPC random forest | 0.73 [0.64–0.80] | 0.15 [0.08–0.26] | n/a | +0.028 [-0.032, +0.101] |
| AAC+DPC SVM | 0.67 [0.56–0.78] | 0.15 [0.08–0.29] | n/a | +0.079 [-0.021, +0.186] |
| ablation: no random-fragment negatives | 0.66 [0.57–0.74] | 0.09 [0.06–0.15] | n/a | +0.096 [+0.014, +0.175] |
| ablation: benchmark negatives down-weighted | 0.78 [0.69–0.85] | 0.23 [0.12–0.38] | n/a | -0.022 [-0.063, +0.009] |

## Calibration of the production model

| Task | Reference negatives | ECE | Brier | prevalence in this evaluation |
|---|---|---|---|---|
| kokumi | vs random fragments | 0.424 | 0.250 | 0.07 |
| umami | vs benchmark negatives | 0.123 | 0.193 | 0.53 |
| umami | vs random fragments | 0.299 | 0.229 | 0.21 |
| bitter | vs benchmark negatives | 0.111 | 0.188 | 0.65 |
| bitter | vs random fragments | 0.271 | 0.174 | 0.28 |
| sweet | vs random fragments | 0.427 | 0.256 | 0.06 |

Expected calibration error depends on the class mix of the evaluation set, which here is set by the sampling of negatives; the scores are ranking scores anchored to decision thresholds, not frequencies (see Section 6 of the reports).