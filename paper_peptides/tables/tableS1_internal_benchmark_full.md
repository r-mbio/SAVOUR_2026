**Table S1. Internal benchmark in full**

| Task | Method | AUC vs random fragments | AP vs random fragments | AUC vs benchmark negatives | Δ AUC (SAVOUR model − method) [95 % CI] |
|---|---|---|---|---|---|
| kokumi | SAVOUR model | 0.84 [0.76–0.91] | 0.49 [0.32–0.65] | n/a | — |
| kokumi | ESM-2 + features (retrained) | 0.83 [0.74–0.91] | 0.45 [0.29–0.62] | n/a | 0.008 [-0.019–0.032] |
| kokumi | ESM-2 embedding only | 0.83 [0.74–0.91] | 0.45 [0.29–0.62] | n/a | 0.009 [-0.018–0.032] |
| kokumi | 15 physicochemical features | 0.73 [0.64–0.83] | 0.29 [0.18–0.47] | n/a | 0.109 [0.033–0.190] |
| kokumi | best single physicochemical feature | 0.69 [0.59–0.78] | 0.21 [0.11–0.33] | n/a | 0.151 [0.072–0.230] |
| kokumi | dipeptide propensity (SCM-style) | 0.68 [0.57–0.78] | 0.32 [0.18–0.47] | n/a | 0.166 [0.066–0.275] |
| kokumi | AAC+DPC random forest | 0.79 [0.69–0.87] | 0.44 [0.28–0.59] | n/a | 0.055 [0.012–0.101] |
| kokumi | AAC+DPC SVM | 0.72 [0.62–0.81] | 0.27 [0.15–0.42] | n/a | 0.121 [0.050–0.205] |
| kokumi | ablation: no random-fragment negatives | 0.67 [0.56–0.78] | 0.26 [0.15–0.42] | n/a | 0.168 [0.093–0.248] |
| kokumi | ablation: benchmark negatives down-weighted | 0.83 [0.74–0.91] | 0.45 [0.29–0.62] | n/a | 0.008 [-0.019–0.032] |
| umami | SAVOUR model | 0.79 [0.75–0.83] | 0.51 [0.43–0.60] | 0.80 [0.75–0.85] | — |
| umami | ESM-2 + features (retrained) | 0.77 [0.73–0.81] | 0.46 [0.39–0.56] | 0.75 [0.69–0.81] | 0.024 [0.007–0.041] |
| umami | ESM-2 embedding only | 0.77 [0.72–0.81] | 0.46 [0.38–0.56] | 0.75 [0.69–0.80] | 0.024 [0.006–0.041] |
| umami | 15 physicochemical features | 0.73 [0.68–0.78] | 0.43 [0.35–0.52] | 0.76 [0.70–0.82] | 0.064 [0.034–0.094] |
| umami | best single physicochemical feature | 0.70 [0.65–0.75] | 0.38 [0.31–0.46] | 0.84 [0.80–0.88] | 0.092 [0.060–0.126] |
| umami | dipeptide propensity (SCM-style) | 0.75 [0.70–0.79] | 0.43 [0.36–0.52] | 0.82 [0.77–0.86] | 0.043 [0.012–0.073] |
| umami | AAC+DPC random forest | 0.78 [0.74–0.82] | 0.46 [0.38–0.56] | 0.82 [0.77–0.87] | 0.012 [-0.013–0.037] |
| umami | AAC+DPC SVM | 0.75 [0.71–0.79] | 0.43 [0.36–0.52] | 0.71 [0.65–0.77] | 0.043 [0.008–0.080] |
| umami | ablation: no random-fragment negatives | 0.63 [0.58–0.68] | 0.31 [0.25–0.39] | 0.90 [0.86–0.94] | 0.164 [0.120–0.210] |
| umami | ablation: benchmark negatives down-weighted | 0.77 [0.73–0.82] | 0.47 [0.39–0.56] | 0.73 [0.67–0.79] | 0.021 [0.004–0.037] |
| bitter | SAVOUR model | 0.94 [0.91–0.96] | 0.88 [0.85–0.92] | 0.80 [0.75–0.85] | — |
| bitter | ESM-2 + features (retrained) | 0.91 [0.88–0.93] | 0.83 [0.78–0.87] | 0.75 [0.69–0.80] | 0.031 [0.017–0.044] |
| bitter | ESM-2 embedding only | 0.90 [0.88–0.93] | 0.83 [0.78–0.87] | 0.75 [0.69–0.80] | 0.031 [0.018–0.045] |
| bitter | 15 physicochemical features | 0.85 [0.82–0.88] | 0.70 [0.63–0.77] | 0.68 [0.62–0.75] | 0.087 [0.064–0.112] |
| bitter | best single physicochemical feature | 0.75 [0.71–0.78] | 0.45 [0.39–0.51] | 0.68 [0.61–0.74] | 0.192 [0.157–0.226] |
| bitter | dipeptide propensity (SCM-style) | 0.87 [0.84–0.90] | 0.80 [0.74–0.84] | 0.80 [0.75–0.85] | 0.065 [0.039–0.092] |
| bitter | AAC+DPC random forest | 0.91 [0.89–0.94] | 0.84 [0.79–0.88] | 0.79 [0.74–0.84] | 0.022 [0.007–0.037] |
| bitter | AAC+DPC SVM | 0.86 [0.82–0.89] | 0.78 [0.73–0.83] | 0.81 [0.76–0.85] | 0.077 [0.050–0.107] |
| bitter | ablation: no random-fragment negatives | 0.79 [0.75–0.82] | 0.63 [0.57–0.70] | 0.76 [0.71–0.81] | 0.146 [0.119–0.178] |
| bitter | ablation: benchmark negatives down-weighted | 0.91 [0.88–0.93] | 0.83 [0.79–0.87] | 0.74 [0.68–0.80] | 0.028 [0.015–0.041] |
| sweet | SAVOUR model | 0.75 [0.66–0.83] | 0.21 [0.11–0.38] | n/a | — |
| sweet | ESM-2 + features (retrained) | 0.78 [0.69–0.85] | 0.23 [0.12–0.38] | n/a | -0.022 [-0.063–0.009] |
| sweet | ESM-2 embedding only | 0.78 [0.69–0.85] | 0.23 [0.12–0.38] | n/a | -0.021 [-0.062–0.011] |
| sweet | 15 physicochemical features | 0.71 [0.60–0.80] | 0.15 [0.08–0.28] | n/a | 0.046 [-0.016–0.111] |
| sweet | best single physicochemical feature | 0.69 [0.60–0.77] | 0.10 [0.06–0.18] | n/a | 0.066 [-0.029–0.159] |
| sweet | dipeptide propensity (SCM-style) | 0.56 [0.44–0.66] | 0.09 [0.05–0.17] | n/a | 0.194 [0.071–0.307] |
| sweet | AAC+DPC random forest | 0.73 [0.64–0.80] | 0.15 [0.08–0.26] | n/a | 0.028 [-0.032–0.101] |
| sweet | AAC+DPC SVM | 0.67 [0.56–0.78] | 0.15 [0.08–0.29] | n/a | 0.079 [-0.021–0.186] |
| sweet | ablation: no random-fragment negatives | 0.66 [0.57–0.74] | 0.09 [0.06–0.15] | n/a | 0.096 [0.014–0.175] |
| sweet | ablation: benchmark negatives down-weighted | 0.78 [0.69–0.85] | 0.23 [0.12–0.38] | n/a | -0.022 [-0.063–0.009] |
