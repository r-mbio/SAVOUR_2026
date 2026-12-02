#!/usr/bin/env python
"""Evaluate several taste-model stacks on exactly the same held-out rows (the `test` partition of
scripts/train_taste_v2.py: similarity-grouped, plus the v1 pipeline's own held-out peptides).

  python scripts/eval_taste_models.py --v2-prev /path/to/older/taste_v2
Each stack runs in its own process because the active scorer is chosen at model-initialisation time.
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))

STACKS = {
    "v1_esm35m": {"TASTE_V2_DISABLE": "1"},
    "v2_current": {},
}


def evaluate_here():
    import numpy as np
    from scripts import train_taste_v2 as T
    from modules.taste import multitaste_model as mm
    mm.initialize_models(BACKEND / "data" / "seed")
    known, explicit_neg, _ = T.load_master()
    labeled, part, bg = T.make_split(known, explicit_neg, 13)
    rows = [(s, False) for s in labeled if part[s] == "test"] + [(s, True) for s in bg["test"]]
    import csv as _csv
    sp = BACKEND / "models" / "taste_v2" / "split.csv"
    if sp.exists():                      # the evaluation rows must be exactly the rows the model was held out from
        saved = {(r["sequence"], r["partition"], r["is_background_window"]) for r in _csv.DictReader(open(sp)) if r["partition"] == "test"}
        mine = {(s, "test", str(int(b))) for s, b in rows}
        assert saved == mine, f"test split differs from models/taste_v2/split.csv ({len(saved ^ mine)} rows)"
    attr = {"kokumi": "kokumi_score", "umami": "umami_score", "bitter": "bitter_score", "sweet": "sweet_score"}
    scores = {t: np.array([getattr(mm.score_peptide(s), a) for s, _ in rows]) for t, a in attr.items()}
    isbg = np.array([b for _, b in rows])
    out = {"backend": mm.get_scoring_backend(), "tasks": {}}
    save_path = os.environ.get("SAVE_PREDICTIONS")
    preds = {}
    for t in T.TASKS:
        y = np.array([1 if (not b and t in known.get(s, ())) else 0 for s, b in rows])
        m = T.metrics_block(y, scores[t], isbg, 0.5)
        ex = np.array([(not b) and (s in explicit_neg[t]) for s, b in rows])
        if ex.sum() >= 10 and y.sum() >= 10:
            from sklearn.metrics import roc_auc_score
            mk = (y == 1) | ex
            m["auc_vs_experimental_negatives"] = round(float(roc_auc_score(y[mk], scores[t][mk])), 4)
        out["tasks"][t] = m
        preds[f"{t}_y"], preds[f"{t}_score"], preds[f"{t}_bg"], preds[f"{t}_exneg"] = y, scores[t], isbg, ex
    if save_path:
        np.savez_compressed(save_path, **preds)
    print("RESULT " + json.dumps(out))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v2-prev", help="directory of an older taste_v2 model to include")
    ap.add_argument("--internal", action="store_true")
    a = ap.parse_args()
    if a.internal:
        return evaluate_here()
    stacks = dict(STACKS)
    if a.v2_prev:
        stacks["v2_previous_(contaminated_labels)"] = {"TASTE_V2_DIR": a.v2_prev}
    stacks["v2_current"] = {"SAVE_PREDICTIONS": str(BACKEND / "models" / "taste_v2" / "test_predictions.npz")}
    results = {}
    for name, env in stacks.items():
        p = subprocess.run([sys.executable, __file__, "--internal"], env={**os.environ, **env},
                           capture_output=True, text=True)
        line = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
        results[name] = json.loads(line[-1][7:]) if line else {"error": p.stderr[-400:]}
    print(json.dumps(results, indent=2))
    (BACKEND / "models" / "taste_v2" / "comparison.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
