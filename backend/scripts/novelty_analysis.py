#!/usr/bin/env python
"""Per-peptide novelty relative to the literature, judged against what random fragments would show by chance.

For every peptide shortlisted in the stored runs (top N per run) it reports
  - exact literature match (any taste) and for which taste,
  - nearest known taste peptide (normalised edit similarity = 1 - Levenshtein / max length) and its taste labels,
  - sub-/super-string relation to a known peptide (>= 3 shared residues in order),
  - scramble of a known peptide (same composition),
  - chance level: the share of random protein fragments of the SAME length whose nearest-known similarity is at least as high
    (a 3-mer is always close to some 3-mer in a table of 1,700 peptides, so raw similarity alone says little).
Writes results/analysis/novelty_per_peptide.csv, novelty_summary.json and fig_novelty.png.

  python scripts/novelty_analysis.py [--top 25]
"""
import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))


from modules.reporting import novelty as N  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--results", default="results")
    ap.add_argument("--n-random", type=int, default=250)
    a = ap.parse_args()
    root = BACKEND / a.results
    known, _ = N.known_table()

    # candidate peptides across all stored runs
    cand = defaultdict(lambda: {"runs": set(), "best_rank": 999})
    for js in sorted(list(root.glob("panel/*/discovery_report.json")) + list(root.glob("flagship/*/report/*.json")) + list(root.glob("controls/*/report/*.json"))):
        r = json.loads(js.read_text())
        name = js.parent.name if js.name == "discovery_report.json" else js.parent.parent.name
        for p in (r.get("peptides") or [])[:a.top]:
            c = cand[p["sequence"]]
            c["runs"].add(name)
            c["best_rank"] = min(c["best_rank"], p["rank"])
            c["evidence"] = p.get("evidence")
    seqs = sorted(cand)
    print(f"{len(seqs)} unique shortlisted peptides", flush=True)

    chance = {}
    chance_rel = {}
    for L in sorted({len(x) for x in seqs}):
        sims, p_sub, p_scr = N.chance(L, a.n_random)
        chance[L] = np.array(sims)
        chance_rel[L] = (p_sub, p_scr)
        print(f"  chance level for length {L}: median nearest-known similarity {np.median(chance[L]):.2f}", flush=True)
    rows = []
    for s_ in seqs:
        r = N.classify(s_)
        r.update({"n_runs": len(cand[s_]["runs"]), "best_rank": cand[s_]["best_rank"]})
        rows.append(r)
    out = root / "analysis"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "novelty_per_peptide.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    classes = defaultdict(int)
    for r in rows:
        classes[r["novelty_class"]] += 1
    summary = {"n_peptides": len(rows), "classes": dict(classes),
               "median_nearest_similarity": float(np.median([r["nearest_similarity"] for r in rows])),
               "median_chance_similarity_by_length": {str(L): float(np.median(v)) for L, v in chance.items()},
               "chance_rate_substring_of_known_by_length": {str(L): round(v[0], 3) for L, v in chance_rel.items()},
               "chance_rate_scramble_of_known_by_length": {str(L): round(v[1], 3) for L, v in chance_rel.items()},
               "observed_rate_substring_by_length": {str(L): round(sum(1 for r in rows if r["length"] == L and r["novelty_class"].startswith("sub/")) / max(1, sum(1 for r in rows if r["length"] == L)), 3) for L in sorted(chance_rel)},
               "observed_rate_scramble_by_length": {str(L): round(sum(1 for r in rows if r["length"] == L and r["novelty_class"].startswith("scramble")) / max(1, sum(1 for r in rows if r["length"] == L)), 3) for L in sorted(chance_rel)},
               "by_length": {str(L): sum(1 for r in rows if r["length"] == L) for L in sorted({r["length"] for r in rows})}}
    (out / "novelty_summary.json").write_text(json.dumps(summary, indent=2))
    try:
        from modules.reporting.discovery_report import PALETTE, _mpl
        plt = _mpl()
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
        order = ["known (exact literature match)", "scramble of a known peptide", "sub/superstring of a known peptide",
                 "close to a known peptide (beyond chance)", "novel (similarity within chance)"]
        vals = [classes.get(k, 0) for k in order]
        axes[0].barh(range(len(order))[::-1], vals, color=[PALETTE["blue"], PALETTE["purple"], PALETTE["sky"], PALETTE["orange"], PALETTE["green"]])
        axes[0].set_yticks(range(len(order))[::-1], [k.split(" (")[0] for k in order], fontsize=7)
        axes[0].set_xlabel("shortlisted peptides"); axes[0].set_title("(a) Relation to known taste peptides", fontsize=8.5)
        for L in sorted(chance):
            if L in (3, 4, 5):
                axes[1].hist(chance[L], bins=np.linspace(0, 1, 11), histtype="step", lw=1.3, label=f"random {L}-mers", density=True)
        axes[1].hist([r["nearest_similarity"] for r in rows], bins=np.linspace(0, 1, 11), color="#bbbbbb", alpha=0.7, density=True, label="shortlisted")
        axes[1].set_xlabel("similarity to nearest known peptide"); axes[1].legend(fontsize=6.5); axes[1].set_title("(b) Against chance", fontsize=8.5)
        fig.tight_layout()
        fig.savefig(out / "fig_novelty.png")
        plt.close(fig)
    except Exception as exc:
        print("figure skipped:", exc)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
