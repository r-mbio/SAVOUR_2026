"""
NOT USED IN PRODUCTION. Superseded by train_esm_classifier_separate.py (separate
classifier per taste outperformed this joint 3-output model by a small but
consistent margin across every retrain today -- see that file's docstring). Kept
for reproducibility of the architecture comparison.

SAVOUR -- ESM2-embedding taste classifier.

Replaces the from-scratch sequence embedding (trained on ~2000 unique labeled
peptides, honest Macro F1 ~0.66 -- see train_ensemble.py's leakage finding) with
frozen embeddings from ESM2 (pretrained on ~65M real protein sequences), fused with
the codebase's own canonical 15-dim literature feature vector
(modules/peptides/peptide_features.py), then a small MLP head trained on top.

Trains ONLY on data/peptides/analysis/splits/train_oversampled.csv (built from
train.csv, which itself excludes val/test) -- never the raw combined_*.csv glob
that caused the leakage in the first place. Model selection uses validation Macro
F1 (not training loss), and the held-out test.csv is touched exactly once, at the
end, for the final honest number.
"""
from __future__ import annotations
import csv
import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from sklearn.metrics import f1_score

BACKEND_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BACKEND_DIR))

from modules.peptides.peptide_features import compute_features, _feature_vector  # noqa: E402

SPLITS_DIR = BACKEND_DIR / "data" / "peptides" / "analysis" / "splits"
LABELS = ["kokumi", "umami", "bitter"]
THRESHOLDS = [0.75, 0.35, 0.45]


def load_rows(csv_path: Path):
    with open(csv_path) as fh:
        return list(csv.DictReader(fh))


def get_esm_model(name: str = "esm2_t12_35M_UR50D"):
    import esm
    model, alphabet = getattr(esm.pretrained, name)()
    model.eval()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.to(device)
    return model, alphabet, device


def embed_unique_sequences(sequences, model, alphabet, device, repr_layer: int, batch_size: int = 16):
    """Mean-pool per-residue ESM2 representations (excluding BOS/EOS) for each
    unique sequence. Returns dict sequence -> np.ndarray[embed_dim]."""
    batch_converter = alphabet.get_batch_converter()
    uniq = sorted(set(sequences))
    out = {}
    with torch.no_grad():
        for i in range(0, len(uniq), batch_size):
            chunk = uniq[i:i + batch_size]
            data = [(f"s{i}", s) for i, s in enumerate(chunk)]
            _, _, tokens = batch_converter(data)
            tokens = tokens.to(device)
            result = model(tokens, repr_layers=[repr_layer])
            reps = result["representations"][repr_layer]  # [B, L, D]
            for j, seq in enumerate(chunk):
                # tokens layout: [BOS, residues..., EOS, pad...]; real residues are 1..len(seq)
                vec = reps[j, 1:1 + len(seq)].mean(dim=0).cpu().numpy()
                out[seq] = vec
    return out


def literature_features(sequences):
    out = {}
    for seq in set(sequences):
        feats = compute_features(seq)
        out[seq] = np.array(_feature_vector(feats), dtype=np.float32)
    return out


class FusedClassifier(nn.Module):
    def __init__(self, esm_dim: int, lit_dim: int, num_classes: int = 3, dropout: float = 0.3):
        super().__init__()
        in_dim = esm_dim + lit_dim
        self.net = nn.Sequential(
            nn.Linear(in_dim, 128), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(128, 32), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(32, num_classes),
        )

    def forward(self, x):
        return self.net(x)


def build_xy(rows, esm_embeds, lit_embeds):
    X, y = [], []
    for r in rows:
        seq = r["sequence"].strip().upper()
        if seq not in esm_embeds:
            continue
        X.append(np.concatenate([esm_embeds[seq], lit_embeds[seq]]))
        y.append([int(r["kokumi"]), int(r["umami"]), int(r["bitter"])])
    return np.array(X, dtype=np.float32), np.array(y, dtype=np.float32)


def macro_f1_at_thresholds(probs, y_true, thresholds):
    y_pred = np.zeros_like(y_true)
    for i, t in enumerate(thresholds):
        y_pred[:, i] = (probs[:, i] > t).astype(int)
    return f1_score(y_true, y_pred, average="macro", zero_division=0)


def main():
    train_rows = load_rows(SPLITS_DIR / "train_oversampled.csv")
    val_rows = load_rows(SPLITS_DIR / "val.csv")
    test_rows = load_rows(SPLITS_DIR / "test.csv")

    all_seqs = (
        [r["sequence"].strip().upper() for r in train_rows]
        + [r["sequence"].strip().upper() for r in val_rows]
        + [r["sequence"].strip().upper() for r in test_rows]
    )

    print(f"Loading ESM2 (frozen, pretrained on real protein sequences)...")
    esm_model, alphabet, device = get_esm_model()
    print(f"Embedding {len(set(all_seqs))} unique sequences with ESM2...")
    esm_embeds = embed_unique_sequences(all_seqs, esm_model, alphabet, device, repr_layer=12)
    esm_dim = next(iter(esm_embeds.values())).shape[0]
    print(f"ESM2 embed dim: {esm_dim}")

    print("Computing canonical literature feature vectors...")
    lit_embeds = literature_features(all_seqs)
    lit_dim = next(iter(lit_embeds.values())).shape[0]
    print(f"Literature feature dim: {lit_dim}")

    X_train, y_train = build_xy(train_rows, esm_embeds, lit_embeds)
    X_val, y_val = build_xy(val_rows, esm_embeds, lit_embeds)
    X_test, y_test = build_xy(test_rows, esm_embeds, lit_embeds)
    print(f"train={len(X_train)} val={len(X_val)} test={len(X_test)}")

    # Normalize features (fit on train only)
    mu, sigma = X_train.mean(axis=0), X_train.std(axis=0) + 1e-6
    X_train_n = (X_train - mu) / sigma
    X_val_n = (X_val - mu) / sigma
    X_test_n = (X_test - mu) / sigma

    model = FusedClassifier(esm_dim, lit_dim, num_classes=3).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)

    pos = y_train.sum(axis=0)
    neg = len(y_train) - pos
    pos_weight = torch.tensor(neg / np.maximum(pos, 1), dtype=torch.float32).to(device)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight)

    X_train_t = torch.tensor(X_train_n, dtype=torch.float32).to(device)
    y_train_t = torch.tensor(y_train, dtype=torch.float32).to(device)
    X_val_t = torch.tensor(X_val_n, dtype=torch.float32).to(device)

    best_val_f1 = -1.0
    best_state = None
    n = len(X_train_t)
    batch_size = 64
    for epoch in range(200):
        model.train()
        perm = torch.randperm(n)
        total_loss = 0.0
        for i in range(0, n, batch_size):
            idx = perm[i:i + batch_size]
            xb, yb = X_train_t[idx], y_train_t[idx]
            out = model(xb)
            loss = loss_fn(out, yb)
            opt.zero_grad()
            loss.backward()
            opt.step()
            total_loss += loss.item() * len(idx)

        model.eval()
        with torch.no_grad():
            val_probs = torch.sigmoid(model(X_val_t)).cpu().numpy()
        val_f1 = macro_f1_at_thresholds(val_probs, y_val, THRESHOLDS)
        if val_f1 > best_val_f1:
            best_val_f1 = val_f1
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        if (epoch + 1) % 20 == 0:
            print(f"epoch {epoch+1}: train_loss={total_loss/n:.4f} val_macro_f1={val_f1:.4f} (best={best_val_f1:.4f})")

    model.load_state_dict(best_state)
    model.eval()
    with torch.no_grad():
        test_probs = torch.sigmoid(model(torch.tensor(X_test_n, dtype=torch.float32).to(device))).cpu().numpy()
    test_f1 = macro_f1_at_thresholds(test_probs, y_test, THRESHOLDS)
    test_f1_05 = macro_f1_at_thresholds(test_probs, y_test, [0.5, 0.5, 0.5])
    print(f"\nBest val Macro F1: {best_val_f1:.4f}")
    print(f"HONEST test Macro F1 (deployed thresholds {THRESHOLDS}): {test_f1:.4f}")
    print(f"HONEST test Macro F1 (0.5 thresholds): {test_f1_05:.4f}")

    out_path = BACKEND_DIR / "models" / "transformer_peptide" / "torch_taste_model_esm_fused.pt"
    torch.save({
        "state_dict": best_state, "esm_dim": esm_dim, "lit_dim": lit_dim,
        "mu": mu, "sigma": sigma, "labels": LABELS, "thresholds": THRESHOLDS,
        "test_macro_f1": test_f1,
    }, out_path)
    print(f"Saved fused classifier head to {out_path}")


if __name__ == "__main__":
    raise SystemExit(main())
