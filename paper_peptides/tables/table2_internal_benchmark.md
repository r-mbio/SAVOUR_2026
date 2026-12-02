**Table 2. Internal benchmark: AUC against random protein fragments**

| Method | kokumi AUC [95 % CI] | umami AUC [95 % CI] | bitter AUC [95 % CI] | sweet AUC [95 % CI] |
|---|---|---|---|---|
| SAVOUR model | 0.84 [0.76–0.91] | 0.79 [0.75–0.83] | 0.94 [0.91–0.96] | 0.75 [0.66–0.83] |
| ESM-2 + features (retrained) | 0.83 [0.74–0.91] | 0.77 [0.73–0.81] | 0.91 [0.88–0.93] | 0.78 [0.69–0.85] |
| ESM-2 embedding only | 0.83 [0.74–0.91] | 0.77 [0.72–0.81] | 0.90 [0.88–0.93] | 0.78 [0.69–0.85] |
| 15 physicochemical features | 0.73 [0.64–0.83] | 0.73 [0.68–0.78] | 0.85 [0.82–0.88] | 0.71 [0.60–0.80] |
| best single physicochemical feature | 0.69 [0.59–0.78] | 0.70 [0.65–0.75] | 0.75 [0.71–0.78] | 0.69 [0.60–0.77] |
| dipeptide propensity (SCM-style) | 0.68 [0.57–0.78] | 0.75 [0.70–0.79] | 0.87 [0.84–0.90] | 0.56 [0.44–0.66] |
| AAC+DPC random forest | 0.79 [0.69–0.87] | 0.78 [0.74–0.82] | 0.91 [0.89–0.94] | 0.73 [0.64–0.80] |
| AAC+DPC SVM | 0.72 [0.62–0.81] | 0.75 [0.71–0.79] | 0.86 [0.82–0.89] | 0.67 [0.56–0.78] |
| ablation: no random-fragment negatives | 0.67 [0.56–0.78] | 0.63 [0.58–0.68] | 0.79 [0.75–0.82] | 0.66 [0.57–0.74] |
| ablation: benchmark negatives down-weighted | 0.83 [0.74–0.91] | 0.77 [0.73–0.82] | 0.91 [0.88–0.93] | 0.78 [0.69–0.85] |

Baselines are re-implementations of published method families retrained on the identical split, not the published web servers. The SCM-style baseline is without the genetic-algorithm tuning of the original. 95 % bootstrap intervals over test rows (1000 resamples).
