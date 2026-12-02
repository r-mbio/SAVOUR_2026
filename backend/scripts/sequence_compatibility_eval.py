"""Evaluate the rule-based sequence-compatibility (pharmacophore) score on all taste_master peptides, excluding the peptides of the
docking enrichment run on which its weight in the docking score was chosen.

The rules were written with knowledge of the taste literature, so this is NOT an independent validation of the rules; it is a larger
test that does not reuse the peptides on which the choice of weight was made. AUC with a paired bootstrap interval, against
(a) the labelled negatives of the same task and (b) length-matched random negatives (all labelled negatives re-weighted by length is
not needed: the length-only AUC is reported as the control).
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

B = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(B))
from modules.docking.taste_receptor_docking import TasteReceptorDocking  # noqa: E402

AA = set("ACDEFGHIKLMNPQRSTVWY")
TASK = {"kokumi": "casr", "umami": "t1r1_t1r3", "bitter": "t2r", "sweet": "sweet_t1r2_t1r3"}

eng = TasteReceptorDocking()
eng.gnina = None                                           # sequence rules only; no docking needed here
used = {r["sequence"] for r in csv.DictReader(open(B / "results" / "analysis" / "docking_enrichment.csv"))}


def auc(y, s):
    y, s = np.asarray(y), np.asarray(s, float)
    pos, neg = s[y == 1], s[y == 0]
    return float(((pos[:, None] > neg[None]) + 0.5 * (pos[:, None] == neg[None])).mean())


def ci(y, s, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    y, s = np.asarray(y), np.asarray(s, float)
    out = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            out.append(auc(y[i], s[i]))
    return [round(float(np.quantile(out, 0.025)), 3), round(float(np.quantile(out, 0.975)), 3)]


rows = [r for r in csv.DictReader(open(B / "data" / "peptides" / "taste_master.csv"))
        if 2 <= len(r["sequence"]) <= 8 and set(r["sequence"]) <= AA and r["sequence"] not in used and r["task"] in TASK]
res = {}
for task, rec in TASK.items():
    seen, y, s, L = set(), [], [], []
    for r in rows:
        if r["task"] != task or r["sequence"] in seen:
            continue
        seen.add(r["sequence"])
        y.append(int(r["label"]))
        s.append(eng.dock_peptide(r["sequence"], rec).pharmacophore_score)
        L.append(len(r["sequence"]))
    y = np.array(y)
    if y.sum() < 10 or (1 - y).sum() < 10:
        continue
    res[task] = {"receptor": rec, "n_pos": int(y.sum()), "n_neg": int((1 - y).sum()), "auc": round(auc(y, s), 3), "ci": ci(y, s),
                 "length_only_auc": round(auc(y, L), 3), "length_only_ci": ci(y, L)}
    print(task, res[task], flush=True)
out = {"note": "Sequence-compatibility (pharmacophore) score on taste_master peptides not used to choose its weight. Rules were written with knowledge of the taste literature: not an independent validation.", "tasks": res}
(B / "results" / "analysis" / "sequence_compatibility_eval.json").write_text(json.dumps(out, indent=1))
