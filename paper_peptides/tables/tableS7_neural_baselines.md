**Table S7. Sequence-only neural networks trained from scratch on the clean split**

| Taste | CNN AUC [95 % CI] | Transformer AUC [95 % CI] | SAVOUR sequence model AUC | CNN width / lr | Transformer width / lr | Test positives |
|---|---|---|---|---|---|---|
| kokumi | 0.737 [0.626–0.835] | 0.839 [0.752–0.912] | 0.834 | 32 / 0.003 | 64 / 0.001 | 38 |
| umami | 0.794 [0.748–0.837] | 0.778 [0.733–0.818] | 0.771 | 64 / 0.001 | 64 / 0.0003 | 139 |
| bitter | 0.895 [0.867–0.920] | 0.891 [0.864–0.917] | 0.905 | 64 / 0.001 | 128 / 0.001 | 200 |
| sweet | 0.751 [0.660–0.829] | 0.749 [0.641–0.850] | 0.777 | 32 / 0.001 | 128 / 0.0003 | 30 |

AUC against random protein fragments on the held-out similarity-grouped test split, same rows, negatives and weights as Table S1. One binary model per taste, input is the amino-acid sequence only (no protein language model, no literature features). Four settings of width and learning rate per architecture, three seeds each; the setting and the epoch were chosen on validation average precision and the test split was scored once, on the average of the three seeds. These replace the earlier v1 networks, which were trained on contaminated labels.
