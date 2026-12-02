#!/usr/bin/env python
"""Rewrite the curated umami / bitter seed tables and the combined multilabel tables from the
label-correct master table (scripts/rebuild_taste_dataset.py -> data/peptides/taste_master.csv).

Background: the earlier bulk import kept every sequence in some benchmark files as a positive,
including their negative splits (~315 "bitter" and ~299 "umami" verified negatives alone, and 716
sequences carrying both labels). The seed tables feed the random-forest scorers, the sweet model and
the literature lookup used by discovery, so they must agree with the master table.

Originals are kept once as *.pre_repair.bak. Idempotent.
"""
import csv
import json
import shutil
from collections import defaultdict
from pathlib import Path

B = Path(__file__).resolve().parent.parent / "data"
MASTER = B / "peptides" / "taste_master.csv"
if not MASTER.exists():
    raise SystemExit("Run scripts/rebuild_taste_dataset.py first")


def backup(p: Path):
    b = p.with_name(p.name + ".pre_repair.bak")
    if p.exists() and not b.exists():
        shutil.copy2(p, b)


pos = defaultdict(lambda: defaultdict(list))     # task -> seq -> sources
neg = defaultdict(set)
for r in csv.DictReader(open(MASTER)):
    if r["label"] == "1":
        pos[r["task"]][r["sequence"]] = r["sources"].split(";")
    else:
        neg[r["task"]].add(r["sequence"])

report = {}
SCHEMA = {
    "umami": ("known_umami_peptides.csv", ["sequence", "label", "direct_umami", "umami_enhancing", "source", "reference"]),
    "bitter": ("known_bitter_peptides.csv", ["sequence", "label", "ney_q_high", "hydrophobic_terminal", "source", "reference"]),
}
for task, (fname, cols) in SCHEMA.items():
    p = B / "seed" / fname
    backup(p)
    before = sum(1 for _ in csv.DictReader(open(p)))
    rows = []
    for seq, srcs in sorted(pos[task].items()):
        lit = [s.split(":", 1)[1] for s in srcs if s.startswith("literature:")]
        row = {"sequence": seq, "label": task, "source": "general" if lit else ";".join(sorted(srcs)),
               "reference": lit[0] if lit else ""}
        if task == "umami":
            row.update(direct_umami="True", umami_enhancing="False")
        else:
            row.update(ney_q_high="", hydrophobic_terminal="")
        rows.append(row)
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    report[fname] = {"rows_before": before, "rows_after": len(rows)}

# combined multilabel tables (v1 training format): one row per sequence with >= 1 positive label
labels = defaultdict(lambda: {"kokumi": 0, "umami": 0, "bitter": 0, "sweet": 0})
for task, d in pos.items():
    for seq in d:
        labels[seq][task] = 1
for rel, cols in (("peptides/combined_multilabel.csv", ["sequence", "kokumi", "umami", "bitter", "sweet"]),
                  ("peptides/analysis/combined_multilabel_dedup.csv", ["sequence", "kokumi", "umami", "bitter"])):
    p = B / rel
    if p.exists():
        backup(p)
    before = sum(1 for _ in csv.DictReader(open(p))) if p.exists() else 0
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for seq in sorted(labels):
            if any(labels[seq][c] for c in cols[1:]):
                w.writerow([seq] + [labels[seq][c] for c in cols[1:]])
    report[rel] = {"rows_before": before, "rows_after": sum(1 for s in labels if any(labels[s][c] for c in cols[1:]))}

(B / "peptides" / "LABEL_REPAIR.json").write_text(json.dumps(
    {"method": "rewritten from taste_master.csv (per-source label parsing, conflicts dropped)",
     "positives": {t: len(d) for t, d in pos.items()}, "verified_negatives": {t: len(v) for t, v in neg.items()},
     "files": report}, indent=2))
print(json.dumps(report, indent=2))
