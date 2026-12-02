# Official benchmark splits: production recipe (sequence + SMILES chemistry fusion)

Trained on the official training file only, tested once on the official independent test file (see scripts/benchmark_official_fusion.py).

## umami: train 353, independent test 89

| model | AUC | ACC | MCC | Sn | Sp |
|---|---|---|---|---|---|
| sequence only | 0.930 | 0.865 | 0.679 | 0.71 | 0.93 |
| chemistry only | 0.922 | 0.843 | 0.674 | 0.89 | 0.82 |
| fused (production recipe) | 0.933 | 0.865 | 0.736 | 0.96 | 0.82 |

## bitter: train 512, independent test 128

| model | AUC | ACC | MCC | Sn | Sp |
|---|---|---|---|---|---|
| sequence only | 0.948 | 0.836 | 0.676 | 0.78 | 0.89 |
| chemistry only | 0.961 | 0.898 | 0.798 | 0.88 | 0.92 |
| fused (production recipe) | 0.963 | 0.898 | 0.798 | 0.92 | 0.88 |
