"""
THIS IS THE PRODUCTION MODEL. Checkpoints produced by this script
(torch_taste_model_esm_{kokumi,umami,bitter}.pt + esm_separate_ensemble_config.pt)
are loaded by ESM2SeparateTastePredictor in modules/taste/multitaste_model.py and
used as the highest-priority taste predictor in score_peptide(). Re-run this script
to retrain after any change to the train/val/test splits; it will overwrite the
deployed checkpoints in place.

SAVOUR -- ESM2-embedding taste classifiers, trained SEPARATELY per taste.

Tests a specific hypothesis: the joint 3-output model (train_esm_classifier.py)
shares one backbone and one oversampling ratio across kokumi/umami/bitter, even
though their positive rates differ hugely (kokumi ~15%, umami ~61%, bitter ~48%).
If kokumi's gradient signal is getting drowned out by the much larger umami/bitter
losses during joint training (negative transfer), training kokumi as its own
dedicated binary classifier -- with oversampling tuned specifically to ITS class
balance, not a shared ratio -- should show a measurable difference.

Reuses the same ESM2 + literature feature pipeline as train_esm_classifier.py for
a fair comparison; only the oversampling and training loop are per-task.
"""
from __future__ import annotations
import random
import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from sklearn.metrics import f1_score, precision_score, recall_score

BACKEND_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BACKEND_DIR))

from models.transformer_peptide.train_esm_classifier import (  # noqa: E402
    load_rows, get_esm_model, embed_unique_sequences, literature_features, SPLITS_DIR,
)

LABELS = ["kokumi", "umami", "bitter"]
TASK_THRESHOLDS = {"kokumi": 0.75, "umami": 0.35, "bitter": 0.45}
TASK_OVERSAMPLE_TARGET_RATIO = 0.40  # oversample each task's positives independently to ~40% of its own training set


def oversample_for_task(rows, label, target_ratio=TASK_OVERSAMPLE_TARGET_RATIO, seed=42):
    rnd = random.Random(seed)
    pos = [r for r in rows if r[label] == "1"]
    neg = [r for r in rows if r[label] == "0"]
    if not pos:
        return rows
    target_pos = int(target_ratio * len(neg) / max(1e-6, 1 - target_ratio))
    out = list(rows)
    need = target_pos - len(pos)
    i = 0
    while need > 0:
        out.append(pos[i % len(pos)])
        i += 1
        need -= 1
    rnd.shuffle(out)
    return out


class SingleTaskClassifier(nn.Module):
    def __init__(self, esm_dim: int, lit_dim: int, dropout: float = 0.3):
        super().__init__()
        in_dim = esm_dim + lit_dim
        self.net = nn.Sequential(
            nn.Linear(in_dim, 128), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(128, 32), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(32, 1),
        )

    def forward(self, x):
        return self.net(x).squeeze(-1)


def build_x(rows, esm_embeds, lit_embeds):
    X = []
    keep = []
    for r in rows:
        seq = r["sequence"].strip().upper()
        if seq not in esm_embeds:
            continue
        X.append(np.concatenate([esm_embeds[seq], lit_embeds[seq]]))
        keep.append(r)
    return np.array(X, dtype=np.float32), keep


def train_one_task(label, train_rows_raw, val_rows, test_rows, esm_embeds, lit_embeds, device):
    train_rows = oversample_for_task(train_rows_raw, label)
    X_train, train_rows = build_x(train_rows, esm_embeds, lit_embeds)
    y_train = np.array([int(r[label]) for r in train_rows], dtype=np.float32)
    X_val, val_rows_k = build_x(val_rows, esm_embeds, lit_embeds)
    y_val = np.array([int(r[label]) for r in val_rows_k], dtype=np.float32)
    X_test, test_rows_k = build_x(test_rows, esm_embeds, lit_embeds)
    y_test = np.array([int(r[label]) for r in test_rows_k], dtype=np.float32)

    mu, sigma = X_train.mean(axis=0), X_train.std(axis=0) + 1e-6
    X_train_n, X_val_n, X_test_n = (X_train - mu) / sigma, (X_val - mu) / sigma, (X_test - mu) / sigma

    esm_dim_local = next(iter(esm_embeds.values())).shape[0]
    lit_dim_local = next(iter(lit_embeds.values())).shape[0]
    model = SingleTaskClassifier(esm_dim_local, lit_dim_local).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)

    pos = y_train.sum()
    neg = len(y_train) - pos
    pos_weight = torch.tensor(neg / max(pos, 1), dtype=torch.float32).to(device)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight)

    X_train_t = torch.tensor(X_train_n, dtype=torch.float32).to(device)
    y_train_t = torch.tensor(y_train, dtype=torch.float32).to(device)
    X_val_t = torch.tensor(X_val_n, dtype=torch.float32).to(device)

    threshold = TASK_THRESHOLDS[label]
    best_val_f1, best_state = -1.0, None
    n = len(X_train_t)
    batch_size = 64
    for epoch in range(200):
        model.train()
        perm = torch.randperm(n)
        for i in range(0, n, batch_size):
            idx = perm[i:i + batch_size]
            out = model(X_train_t[idx])
            loss = loss_fn(out, y_train_t[idx])
            opt.zero_grad()
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            val_probs = torch.sigmoid(model(X_val_t)).cpu().numpy()
        val_pred = (val_probs > threshold).astype(int)
        val_f1 = f1_score(y_val, val_pred, zero_division=0)
        if val_f1 > best_val_f1:
            best_val_f1 = val_f1
            best_state = {k: v.clone() for k, v in model.state_dict().items()}

    model.load_state_dict(best_state)
    model.eval()
    with torch.no_grad():
        test_probs = torch.sigmoid(model(torch.tensor(X_test_n, dtype=torch.float32).to(device))).cpu().numpy()
    test_pred = (test_probs > threshold).astype(int)
    test_f1 = f1_score(y_test, test_pred, zero_division=0)
    test_p = precision_score(y_test, test_pred, zero_division=0)
    test_r = recall_score(y_test, test_pred, zero_division=0)

    out_path = BACKEND_DIR / "models" / "transformer_peptide" / f"torch_taste_model_esm_{label}.pt"
    torch.save({
        "state_dict": best_state, "esm_dim": esm_dim_local, "lit_dim": lit_dim_local,
        "mu": mu, "sigma": sigma, "label": label, "threshold": threshold,
        "test_f1": test_f1, "test_precision": test_p, "test_recall": test_r,
        "best_val_f1": best_val_f1,
    }, out_path)
    print(f"  saved checkpoint to {out_path}")

    return best_val_f1, test_f1, test_p, test_r, int(pos), len(y_train)


def main():
    train_rows = load_rows(SPLITS_DIR / "train.csv")  # base train, NOT the joint-oversampled file
    val_rows = load_rows(SPLITS_DIR / "val.csv")
    test_rows = load_rows(SPLITS_DIR / "test.csv")

    all_seqs = (
        [r["sequence"].strip().upper() for r in train_rows]
        + [r["sequence"].strip().upper() for r in val_rows]
        + [r["sequence"].strip().upper() for r in test_rows]
    )
    print("Loading ESM2 and embedding sequences (shared across all 3 tasks)...")
    esm_model, alphabet, device = get_esm_model()
    esm_embeds = embed_unique_sequences(all_seqs, esm_model, alphabet, device, repr_layer=12)
    lit_embeds = literature_features(all_seqs)

    results = {}
    for label in LABELS:
        print(f"\n=== Training separate classifier for: {label} ===")
        val_f1, test_f1, test_p, test_r, n_pos, n_train = train_one_task(
            label, train_rows, val_rows, test_rows, esm_embeds, lit_embeds, device,
        )
        results[label] = (val_f1, test_f1, test_p, test_r)
        print(f"  train_pos={n_pos} train_total={n_train} best_val_f1={val_f1:.4f}")
        print(f"  HONEST test F1={test_f1:.4f} precision={test_p:.4f} recall={test_r:.4f}")

    macro = sum(r[1] for r in results.values()) / len(results)
    print(f"\nSEPARATE-TRAINING macro F1: {macro:.4f}")
    for label, (val_f1, test_f1, p, r) in results.items():
        print(f"  {label}: F1={test_f1:.4f} (P={p:.4f} R={r:.4f})")

    manifest = {
        "model_type": "esm2_separate_per_task",
        "esm_model": "esm2_t12_35M_UR50D",
        "labels": LABELS,
        "checkpoints": {label: f"torch_taste_model_esm_{label}.pt" for label in LABELS},
        "thresholds": TASK_THRESHOLDS,
        "test_macro_f1": macro,
        "test_f1_per_label": {label: r[1] for label, r in results.items()},
    }
    manifest_path = BACKEND_DIR / "models" / "transformer_peptide" / "esm_separate_ensemble_config.pt"
    torch.save(manifest, manifest_path)
    print(f"\nSaved ensemble manifest to {manifest_path}")


if __name__ == "__main__":
    raise SystemExit(main())
