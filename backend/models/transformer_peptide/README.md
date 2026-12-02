> **SUPERSEDED.** The scripts in this directory (v1) were trained on contaminated labels (see ../../data/peptides/LABEL_REPAIR.json)
> and their headline F1 numbers are not valid. The production taste models are `models/taste_v2/`
> (`scripts/train_taste_v2.py`); v1 files are kept only as a fallback scorer and for reproducibility. On 2026-11-16 the v1 experiment checkpoints that nothing loads (the `_CLEAN`, `hybrid`, `trained`, `esm_fused`, base and `sweet_candidate` variants) and the trainers of variants nobody uses (`retrain_warmstart`, `train_gnn_classifier`, `train_structure_classifier`, `train_hybrid`, `train_weighted`) were moved out of the repository; what remains is what the loader opens, plus the trainers of those files.

Transformer peptide model

Files:
- `model.py` — small PyTorch Transformer encoder and sequence encoder helper
- `train_transformer.py` — training script that reads peptide CSVs and saves `torch.save(model, path)` compatible with `TorchTastePredictor.load_weights`

Quick start:

Install dependencies (pytorch required):

```bash
pip install torch
```

Train (example):

```bash
PYTHONPATH=. python3 backend/models/transformer_peptide/train_transformer.py --data-dir backend/data/peptides --out backend/models/transformer_peptide/torch_taste_model.pt
```
