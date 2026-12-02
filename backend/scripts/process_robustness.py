#!/usr/bin/env python
"""How robust is the recommended enzyme process to the assumptions behind enzyme cost?

The process search stores every process it evaluated (metadata.process_candidates: objective WITHOUT the cost charge, relative dose and cost
tier of each enzyme). Here the ranking is re-scored offline under sampled assumptions and the share of draws in which the reported process
(or its enzymes) stays on top is counted:
  tier price weights  tier 2 ~ lognormal around 3 (1.2-8), tier 3 ~ lognormal around 10 (4-40)   [base case 1 : 3 : 10]
  cost weight         uniform 0.1 - 1.0                                                          [base case 0.5]
  cost reference      uniform 10 - 40                                                            [base case 20]
  single preference   uniform 0 - 0.10                                                           [base case 0.05]
plus two reference scenarios: cost ignored (weight 0) and cost-dominated (weight 2).

  python scripts/process_robustness.py [--draws 4000]
Writes results/analysis/process_robustness.csv and .json.
"""
import argparse
import csv
import glob
import json
from collections import Counter
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent


def rescore(c, w2, w3, lam, ref, bonus):
    tw = {1: 1.0, 2: w2, 3: w3}
    cost = sum(tw[t] * d for t, d in c["tier_dose"])
    return c["objective_no_cost"] - lam * min(1.0, cost / ref) + (bonus if len(c["enzymes"]) == 1 else 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=4000)
    ap.add_argument("--results", default="results")
    a = ap.parse_args()
    root = BACKEND / a.results
    rng = np.random.RandomState(0)
    draws = [(float(np.clip(np.exp(rng.normal(np.log(3), 0.5)), 1.2, 8)), float(np.clip(np.exp(rng.normal(np.log(10), 0.5)), 4, 40)),
              float(rng.uniform(0.1, 1.0)), float(rng.uniform(10, 40)), float(rng.uniform(0, 0.10))) for _ in range(a.draws)]
    rows, summary = [], {}
    files = sorted(glob.glob(str(root / "panel/*/discovery_report.json")) + glob.glob(str(root / "controls/*/report/*.json")))
    for js in files:
        r = json.loads(Path(js).read_text())
        cands = (r.get("metadata") or {}).get("process_candidates")
        procs = r.get("processes") or []
        if not cands or not procs:
            continue
        name = Path(js).parent.name if Path(js).name == "discovery_report.json" else Path(js).parent.parent.name
        reported = tuple(sorted(procs[0]["enzymes"]))
        top = Counter()
        enz_top = Counter()
        mode = Counter()
        for d in draws:
            best = max(cands, key=lambda c: rescore(c, *d))
            top[tuple(sorted(best["enzymes"]))] += 1
            mode[best["mode"]] += 1
            for e in best["enzymes"]:
                enz_top[e] += 1
        n = len(draws)
        nocost = max(cands, key=lambda c: c["objective_no_cost"] + (0.05 if len(c["enzymes"]) == 1 else 0.0))
        dom = max(cands, key=lambda c: rescore(c, 3, 10, 2.0, 20, 0.05))
        best_set, best_n = top.most_common(1)[0]
        rows.append({"run": name, "reported_process": " + ".join(reported), "share_reported_stays_top": round(top[reported] / n, 3),
                     "most_frequent_top_process": " + ".join(best_set), "share_most_frequent": round(best_n / n, 3),
                     "share_single_enzyme_top": round(mode["single"] / n, 3), "n_distinct_top_processes": len(top),
                     "top_if_cost_ignored": " + ".join(sorted(nocost["enzymes"])), "top_if_cost_dominates": " + ".join(sorted(dom["enzymes"])),
                     "max_tier_in_reported": next(c["max_tier"] for c in cands if tuple(sorted(c["enzymes"])) == reported),
                     "enzymes_in_top_ge_90pct": ",".join(e for e, k in enz_top.items() if k / n >= 0.9)})
    if not rows:
        raise SystemExit("no stored process_candidates; re-run the discovery first")
    with open(root / "analysis" / "process_robustness.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summary = {"draws": a.draws, "n_runs": len(rows), "median_share_reported_stays_top": float(np.median([r["share_reported_stays_top"] for r in rows])),
               "runs_where_reported_stays_top_ge_50pct": sum(1 for r in rows if r["share_reported_stays_top"] >= 0.5),
               "runs_where_reported_equals_most_frequent": sum(1 for r in rows if r["reported_process"] == r["most_frequent_top_process"]),
               "runs_where_cost_changes_the_top_process": sum(1 for r in rows if r["top_if_cost_ignored"] != r["reported_process"]),
               "median_share_single_enzyme_top": float(np.median([r["share_single_enzyme_top"] for r in rows]))}
    (root / "analysis" / "process_robustness.json").write_text(json.dumps({"summary": summary, "rows": rows}, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
