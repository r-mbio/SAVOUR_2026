"""Build a multi-label peptide CSV from seed files.

Outputs: backend/data/peptides/combined_multilabel.csv with columns:
sequence,kokumi,umami,bitter,sweet
"""
from __future__ import annotations

import csv
import random
from pathlib import Path
from typing import Dict, Iterable

ROOT = Path(__file__).resolve().parents[3]
SEED = ROOT / "backend" / "data" / "seed"
OUTDIR = ROOT / "backend" / "data" / "peptides"
OUTDIR.mkdir(parents=True, exist_ok=True)

LABELS = ("kokumi", "umami", "bitter", "sweet")


def _empty_labels() -> Dict[str, int]:
    return {label: 0 for label in LABELS}


def _coerce_label(value) -> int:
    if value in (None, ""):
        return 0
    try:
        return int(float(value))
    except Exception:
        return 1 if str(value).strip() else 0


def _infer_label_from_name(path: Path) -> str:
    stem = path.stem.lower()
    for label in LABELS:
        if label in stem:
            return label
    return ""


def _parse_taste_text(text: str) -> Dict[str, int]:
    labels = _empty_labels()
    if not text:
        return labels
    for item in str(text).replace(";", ",").split(","):
        norm = item.strip().lower()
        if norm in labels:
            labels[norm] = 1
    return labels


def load_seed_rows(path: Path) -> Dict[str, Dict[str, int]]:
    rows: Dict[str, Dict[str, int]] = {}
    if not path.exists():
        return rows

    inferred = _infer_label_from_name(path)
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            seq = raw.get("sequence", "").strip().upper()
            if not seq:
                continue

            labels = _empty_labels()
            for label in LABELS:
                if label in raw:
                    labels[label] = _coerce_label(raw.get(label))

            if not any(labels.values()):
                if inferred:
                    labels[inferred] = 1
                elif raw.get("Taste"):
                    labels.update(_parse_taste_text(raw.get("Taste", "")))
                elif raw.get("label"):
                    label = str(raw.get("label", "")).strip().lower()
                    if label in labels:
                        labels[label] = 1

            if not any(labels.values()):
                continue

            current = rows.setdefault(seq, _empty_labels())
            for label in LABELS:
                current[label] = max(current[label], labels[label])

    return rows


def random_peptide(min_len: int = 2, max_len: int = 8) -> str:
    aa = "ACDEFGHIKLMNPQRSTVWY"
    length = random.randint(min_len, max_len)
    return "".join(random.choice(aa) for _ in range(length))


def _load_all_seed_rows() -> Dict[str, Dict[str, int]]:
    combined: Dict[str, Dict[str, int]] = {}
    for path in sorted(SEED.glob("known_*_peptides.csv")):
        rows = load_seed_rows(path)
        for seq, labels in rows.items():
            current = combined.setdefault(seq, _empty_labels())
            for label in LABELS:
                current[label] = max(current[label], labels[label])

    expanded = OUTDIR / "expanded_from_pmc.csv"
    if expanded.exists():
        with open(expanded, newline="") as fh:
            reader = csv.DictReader(fh)
            for raw in reader:
                seq = raw.get("sequence", "").strip().upper()
                if not seq:
                    continue
                current = combined.setdefault(seq, _empty_labels())
                for label in LABELS:
                    if label in raw:
                        current[label] = max(current[label], _coerce_label(raw.get(label)))
                if raw.get("kokumi") and not current["kokumi"]:
                    current["kokumi"] = 1

    return combined


def build(out_file: Path, n_random_neg: int = 200) -> None:
    labels_by_seq = _load_all_seed_rows()
    known_seqs = set(labels_by_seq)

    random.seed(42)
    negs = set()
    while len(negs) < n_random_neg:
        seq = random_peptide()
        if seq not in known_seqs:
            negs.add(seq)

    rows = []
    for seq in sorted(labels_by_seq):
        row = {"sequence": seq}
        row.update(labels_by_seq[seq])
        rows.append(row)

    for seq in sorted(negs):
        row = {"sequence": seq}
        row.update(_empty_labels())
        rows.append(row)

    out_file.parent.mkdir(parents=True, exist_ok=True)
    with open(out_file, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["sequence", *LABELS])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    out = OUTDIR / "combined_multilabel.csv"
    build(out)
    print("Wrote", out)
