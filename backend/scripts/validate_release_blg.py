"""Release model vs a real peptidomics table: bovine beta-lactoglobulin digested by porcine trypsin (1:200, 37 C, pH 8, 60 min, DH 11.97 %).

    python scripts/validate_release_blg.py            # writes results/validation/release_blg/{result.json,report.md}

Data: Frontiers in Molecular Biosciences 2024, 10.3389/fmolb.2024.1444457 (CC BY), Tables 1A, 1B and 2: 143 peptides (137 unique) identified by LC-MS/MS in the 1 h hydrolysate,
transcribed to data/validation/blg_trypsin/observed_peptides.csv and checked here: every sequence is an exact substring of P02754. Presence only: no intensities.
The paper gives the pH as 8.8 in Methods and 8 in Results; the DH of the 60 min sample is 11.97 %. The BLG was native (not heat-denatured).

Metric: AUC that an observed peptide has a higher predicted amount than an unobserved candidate of the same length, over ALL substrings of 4-40 residues
(ties at zero count one half). Caveat that always applies: LC-MS misses small and very hydrophobic peptides, so some 'unobserved' candidates exist in the digest; the AUC is
therefore a conservative estimate of how well the model ranks what exists. Comparators: the model without structure, and a trivial rule (both ends at a trypsin site).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from modules.chain.chain import read_fasta
from modules.mixture.release import digest_proteins

ROOT = Path(__file__).resolve().parents[1]
LMIN, LMAX = 4, 40


def auc_by_length(score: dict, observed: set, universe: list) -> dict:
    by_len = {}
    for q in universe:
        by_len.setdefault(len(q), []).append((q in observed, score.get(q, 0.0)))
    num = den = 0.0
    for L, rows in by_len.items():
        pos = np.array([s for o, s in rows if o]); neg = np.sort(np.array([s for o, s in rows if not o]))
        if len(pos) == 0 or len(neg) == 0:
            continue
        lo = np.searchsorted(neg, pos, side="left"); hi = np.searchsorted(neg, pos, side="right")
        num += float((lo + 0.5 * (hi - lo)).sum()); den += len(pos) * len(neg)
    return {"auc": num / den if den else float("nan"), "n_pairs": den}


def main():
    seq = next(iter(read_fasta(ROOT / "data/validation/blg_trypsin/blg_P02754.fasta").values()))
    obs = [r["sequence"] for r in csv.DictReader(open(ROOT / "data/validation/blg_trypsin/observed_peptides.csv"))]
    assert all(o in seq for o in obs)
    observed = {o for o in obs if LMIN <= len(o) <= LMAX}
    universe = [seq[i:j] for i in range(len(seq)) for j in range(i + LMIN, min(len(seq), i + LMAX) + 1)]
    dh = 0.1197
    out = {"n_observed_unique": len(set(obs)), "n_in_length_range": len(observed), "n_candidates": len(universe), "dh": dh, "length_range": [LMIN, LMAX], "models": {}}
    runs = {"release model with AlphaFold accessibility (native)": ("P02754", 0.0), "release model, structure ignored": (None, 1.0),
            "release model with AlphaFold accessibility, 50 % denatured": ("P02754", 0.5)}
    for name, (acc, den) in runs.items():
        d = digest_proteins({"BLG": (seq, acc)}, {"BLG": 1.0}, ["trypsin"], dh, den, lmax=LMAX, min_g=1e-12)
        sc = dict(d.peptides)
        res = auc_by_length(sc, observed, universe)
        res["observed_with_nonzero_prediction"] = int(sum(sc.get(o, 0) > 0 for o in observed))
        pct = [float(np.mean([v < sc.get(o, 0) for q, v in sc.items() if len(q) == len(o)])) for o in observed if sc.get(o, 0) > 0]
        res["median_percentile_among_predicted_same_length"] = float(np.median(pct)) if pct else None
        out["models"][name] = res
    tryptic = {q: float(((q[0:1] and (seq.find(q) == 0 or seq[seq.find(q) - 1] in "KR")) and (q[-1] in "KR" or seq.endswith(q)))) for q in set(universe)}
    out["models"]["trivial rule: both ends at a trypsin site"] = auc_by_length(tryptic, observed, universe)
    out["models"]["trivial rule: longer peptide wins"] = auc_by_length({q: float(len(q)) for q in set(universe)}, observed, universe)
    Path("results/validation/release_blg").mkdir(parents=True, exist_ok=True)
    Path("results/validation/release_blg/result.json").write_text(json.dumps(out, indent=1))
    md = ["# Release model vs a real tryptic digest of bovine beta-lactoglobulin", "",
          f"{out['n_observed_unique']} unique peptides identified by LC-MS/MS in a 60 min trypsin hydrolysate (DH 11.97 %); {out['n_in_length_range']} within {LMIN}-{LMAX} residues; "
          f"{out['n_candidates']} candidate substrings. AUC = chance an observed peptide outranks an unobserved one of the same length (0.5 = no skill).", "",
          "| predictor | AUC | observed peptides with predicted amount > 0 | median percentile of observed (among predicted, same length) |", "|---|---|---|---|"]
    for k, v in out["models"].items():
        md.append(f"| {k} | {v['auc']:.3f} | {v.get('observed_with_nonzero_prediction', '')} | {'' if v.get('median_percentile_among_predicted_same_length') is None else round(v['median_percentile_among_predicted_same_length'], 2)} |")
    md += ["", "Limits: presence only, no intensities, so amounts are not validated; one protein, one enzyme, one DH; unobserved candidates include peptides LC-MS cannot detect; "
           "the observed list contains non-tryptic ends (e.g. after Gly) that the trypsin rules treat only through a background rate. This is the first comparison with a real digest "
           "and replaces the six-peptide soy retrodiction as the main evidence for the release model, with the same caveats."]
    Path("results/validation/release_blg/report.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
