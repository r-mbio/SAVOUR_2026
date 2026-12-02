#!/usr/bin/env python3
"""Benchmark the dedicated sweet model with a proper train/val/test split."""
from __future__ import annotations

import csv
import json
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import f1_score, precision_recall_fscore_support
from sklearn.model_selection import train_test_split

PROJECT_ROOT = Path(__file__).resolve().parents[3]
BACKEND_DIR = PROJECT_ROOT / "backend"
for p in (str(PROJECT_ROOT), str(BACKEND_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from backend.modules.taste.sweet_model import SweetTasteModel


def _load_rows(path: Path):
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            seq = (row.get("sequence") or "").strip().upper()
            if not seq:
                continue
            sweet = int(float(row.get("sweet", 0) or 0))
            rows.append((seq, sweet))
    return rows


def _sample_balanced(rows, neg_ratio: int = 3, seed: int = 42):
    pos = [r for r in rows if r[1] == 1]
    neg = [r for r in rows if r[1] == 0]
    rng = random.Random(seed)
    if len(neg) > len(pos) * neg_ratio:
        neg = rng.sample(neg, len(pos) * neg_ratio)
    sampled = pos + neg
    rng.shuffle(sampled)
    return sampled


def _metrics(y_true, y_prob, threshold: float):
    y_pred = (np.asarray(y_prob) >= threshold).astype(int)
    precision, recall, f1, _ = precision_recall_fscore_support(
        y_true, y_pred, average="binary", zero_division=0
    )
    return {
        "threshold": round(threshold, 2),
        "precision": float(precision),
        "recall": float(recall),
        "f1": float(f1),
    }


def main() -> int:
    data_path = PROJECT_ROOT / "backend" / "data" / "peptides" / "combined_multilabel.csv"
    out_path = PROJECT_ROOT / "backend" / "models" / "transformer_peptide" / "sweet_benchmark.json"

    rows = _sample_balanced(_load_rows(data_path), neg_ratio=3, seed=42)
    if not rows:
        raise SystemExit("No sweet benchmark rows found")

    X = [seq for seq, _ in rows]
    y = [lbl for _, lbl in rows]

    X_train_val, X_test, y_train_val, y_test = train_test_split(
        X, y, test_size=0.2, random_state=42, shuffle=True, stratify=y
    )
    X_train, X_val, y_train, y_val = train_test_split(
        X_train_val, y_train_val, test_size=0.25, random_state=42, shuffle=True, stratify=y_train_val
    )

    model = SweetTasteModel()
    if not model.fit_examples(X_train, y_train):
        raise SystemExit("Sweet model training failed")

    val_probs = [model.predict_sequence_proba(seq)[1] for seq in X_val]
    best_thresh = 0.5
    best_f1 = -1.0
    for thresh in np.arange(0.01, 0.99, 0.01):
        f1 = f1_score(y_val, (np.asarray(val_probs) >= thresh).astype(int), zero_division=0)
        if f1 > best_f1:
            best_f1 = f1
            best_thresh = float(thresh)

    test_probs = [model.predict_sequence_proba(seq)[1] for seq in X_test]
    test_metrics = _metrics(y_test, test_probs, best_thresh)

    payload = {
        "train_size": len(X_train),
        "val_size": len(X_val),
        "test_size": len(X_test),
        "train_pos": int(sum(y_train)),
        "val_pos": int(sum(y_val)),
        "test_pos": int(sum(y_test)),
        "val_threshold": round(best_thresh, 2),
        "val_f1": float(best_f1),
        "test_metrics": test_metrics,
        "model_meta": {
            "threshold": model.meta.threshold,
            "val_f1": model.meta.val_f1,
            "n_pos": model.meta.n_pos,
            "n_neg": model.meta.n_neg,
            "version": model.meta.version,
        },
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2)

    print(json.dumps(payload, indent=2))
    print(f"Wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
