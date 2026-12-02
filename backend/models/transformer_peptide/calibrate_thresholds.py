#!/usr/bin/env python3
"""Calibrate decision thresholds for the stable taste ensemble.

This targets the production 3-head checkpoints by default and writes a
`taste_thresholds.json` file next to them. Sweet remains on the heuristic path
when the loaded model exposes only three logits.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import torch
from sklearn.metrics import f1_score
from sklearn.model_selection import train_test_split

PROJECT_ROOT = Path(__file__).resolve().parents[3]
BACKEND_DIR = PROJECT_ROOT / "backend"
for p in (str(PROJECT_ROOT), str(BACKEND_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from backend.models.transformer_peptide.model import encode_sequence


LABELS = ["kokumi", "umami", "bitter", "sweet"]


def _load_rows(path: Path):
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            seq = row["sequence"].strip().upper()
            rows.append((seq, [int(row.get(k, 0) or 0) for k in LABELS]))
    return rows


def _collect_probs(model_a, model_b, rows, max_len: int = 64):
    ys = []
    probs = []
    with torch.no_grad():
        for seq, label in rows:
            x = torch.tensor(encode_sequence(seq, max_len=max_len), dtype=torch.long).unsqueeze(0)
            logits = (model_a(x) + model_b(x)) / 2.0
            ys.append(label)
            probs.append(torch.sigmoid(logits).cpu().numpy()[0])
    return np.asarray(ys), np.asarray(probs)


def _tune_thresholds(y_true: np.ndarray, y_prob: np.ndarray):
    thresholds = {}
    metrics = {}
    n_labels = y_prob.shape[1]
    for i, label in enumerate(LABELS[:n_labels]):
        best_thresh = 0.5
        best_f1 = -1.0
        for thresh in np.arange(0.01, 0.99, 0.01):
            pred = (y_prob[:, i] >= thresh).astype(int)
            f1 = f1_score(y_true[:, i], pred, zero_division=0)
            if f1 > best_f1:
                best_f1 = f1
                best_thresh = float(thresh)
        thresholds[label] = round(best_thresh, 2)
        metrics[label] = round(best_f1, 6)

    if n_labels < len(LABELS):
        thresholds["sweet"] = 0.45
        metrics["sweet"] = None
    return thresholds, metrics


def main() -> int:
    data_path = PROJECT_ROOT / "backend" / "data" / "peptides" / "combined_multilabel.csv"
    model_dir = PROJECT_ROOT / "backend" / "models" / "transformer_peptide"
    cnn_path = model_dir / "torch_taste_model_cnn.pt"
    trans_path = model_dir / "torch_taste_model_transformer.pt"
    out_path = model_dir / "taste_thresholds.json"

    rows = _load_rows(data_path)
    if not rows:
        raise SystemExit("No rows found")

    idxs = list(range(len(rows)))
    _, val_idx = train_test_split(idxs, test_size=0.2, random_state=42, shuffle=True)
    val_rows = [rows[i] for i in val_idx]

    cnn = torch.load(cnn_path, map_location="cpu", weights_only=False)
    trans = torch.load(trans_path, map_location="cpu", weights_only=False)
    cnn.eval()
    trans.eval()

    y_true, y_prob = _collect_probs(cnn, trans, val_rows)
    thresholds, metrics = _tune_thresholds(y_true, y_prob)
    macro = float(f1_score(y_true[:, : y_prob.shape[1]], (y_prob >= np.array([thresholds.get(lbl, 0.5) for lbl in LABELS[: y_prob.shape[1]]])).astype(int), average="macro", zero_division=0))

    payload = {
        "thresholds": thresholds,
        "metrics": metrics,
        "macro_f1": round(macro, 6),
        "model_pair": [cnn_path.name, trans_path.name],
        "split": "random_80_20_seed_42",
    }
    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"Wrote {out_path}")
    print(payload)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
