# Choosing a taste model

The default is the model the whole audit in the peptide paper was run on. Two alternatives are available; the choice is yours.

| `TASTE_MODEL` | Model | Needs GPU | Evidence (test AUC against random fragments, Table S7) |
|---|---|---|---|
| `esm2` (default) | ESM-2 650M embeddings + 15 literature features + logistic regression, fused with a chemistry member | helpful | full audit, calibration, applicability domain |
| `cnn` | convolutional network on the amino-acid sequence | no | kokumi 0.74, umami 0.79, bitter 0.90, sweet 0.75 |
| `transformer` | Transformer encoder on the amino-acid sequence | no | kokumi 0.84, umami 0.78, bitter 0.89, sweet 0.75 |

The intervals of the three overlap, so none is demonstrably better than another on the held-out split (see the paper, section 3.1). Calibration and applicability-domain analyses were done for the default only.

Set it with the environment variable (`TASTE_MODEL=cnn`) or at run time with `set_taste_model("cnn")` in `modules/taste/multitaste_model.py`, which also clears the score cache. `get_model_status()` lists the models that are loaded. The networks are rebuilt with `python scripts/benchmark_neural.py` (about 15 minutes on one GPU).
