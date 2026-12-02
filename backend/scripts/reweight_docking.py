#!/usr/bin/env python
"""Recompute `final_score` of stored docking results from their stored components (no re-docking).

final = w * pharmacophore + (1 - w) * structural with w = modules.docking.taste_receptor_docking.PHARMACOPHORE_WEIGHT; entries without a structural
score keep the pharmacophore score. Idempotent. Used after the docking enrichment test changed the weighting.

  python scripts/reweight_docking.py [--results results]
"""
import argparse
import json
import sys
from pathlib import Path

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from modules.docking.taste_receptor_docking import PHARMACOPHORE_WEIGHT as W  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    a = ap.parse_args()
    root = BACKEND / a.results
    files = sorted(set(root.glob("panel/*/discovery_report.json")) | set(root.glob("flagship/*/*.json")) | set(root.glob("flagship/*/report/*.json"))
                   | set(root.glob("controls/*/*.json")) | set(root.glob("controls/*/report/*.json")))
    n_files = n_entries = 0
    for f in files:
        try:
            r = json.loads(f.read_text())
        except Exception:
            continue
        if not isinstance(r, dict) or "peptides" not in r:
            continue
        changed = False
        for p in r["peptides"]:
            for rec, d in (p.get("docking") or {}).items():
                ph, st = d.get("pharmacophore"), d.get("structural_score")
                if ph is None:
                    continue
                new = round(W * ph + (1.0 - W) * st, 2) if st is not None else ph
                if d.get("final_score") != new or d.get("pharmacophore_weight") != W:
                    d["final_score"], d["pharmacophore_weight"] = new, W
                    changed = True
                    n_entries += 1
        if changed:
            f.write_text(json.dumps(r, indent=2, default=str))
            n_files += 1
    print(f"weight {W}: updated {n_entries} docking entries in {n_files} files")


if __name__ == "__main__":
    main()
