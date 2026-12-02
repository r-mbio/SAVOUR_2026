"""Validate the release model against an observed peptidomics table.

    python scripts/validate_release.py --peptides observed.csv --proteins source.fasta --enzymes alcalase --dh 0.2

observed.csv needs a `sequence` column (peptides identified in the hydrolysate, with or without an `intensity` column). For every observed peptide that is a subsequence of
the supplied proteins, its predicted amount is ranked among all predicted peptides of the same length; the report gives the median percentile, the AUC of predicted amount
for observed versus not-observed peptides of the same length (the fairest single number), and, if intensities are given, the Spearman correlation with predicted amounts.
Use the real DH of the hydrolysate (measured by OPA or TNBS), and run each enzyme the study used. The table must come from a defined hydrolysis of a known protein set."""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from modules.chain.chain import read_fasta
from modules.mixture.release import digest_proteins


def auc_observed_vs_rest(digest, observed, lmax):
    obs = set(observed)
    by_len = {}
    for q, g in digest.peptides.items():
        by_len.setdefault(len(q), []).append((q in obs, g))
    num = den = 0.0
    for L, rows in by_len.items():
        pos = np.array([g for o, g in rows if o]); neg = np.array([g for o, g in rows if not o])
        if len(pos) == 0 or len(neg) == 0:
            continue
        s = np.sort(neg)
        num += float(sum(np.searchsorted(s, p, side="left") + 0.5 * (np.searchsorted(s, p, side="right") - np.searchsorted(s, p, side="left")) for p in pos))
        den += len(pos) * len(neg)
    return num / den if den else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--peptides", required=True)
    ap.add_argument("--proteins", required=True)
    ap.add_argument("--enzymes", nargs="+", default=["alcalase"])
    ap.add_argument("--dh", type=float, required=True)
    ap.add_argument("--denatured", type=float, default=1.0)
    ap.add_argument("--lmax", type=int, default=20)
    a = ap.parse_args()
    seqs = read_fasta(Path(a.proteins))
    rows = list(csv.DictReader(open(a.peptides)))
    obs = [r["sequence"].strip().upper() for r in rows]
    inten = {r["sequence"].strip().upper(): float(r["intensity"]) for r in rows if r.get("intensity")}
    prot = {k: (v, None) for k, v in seqs.items()}
    d = digest_proteins(prot, {k: 1.0 for k in prot}, a.enzymes, a.dh, a.denatured, lmax=a.lmax, min_g=1e-9)
    inprot = [s for s in obs if any(s in v for v, _ in prot.values()) and len(s) <= a.lmax]
    present = [s for s in inprot if d.peptides.get(s, 0) > 0]
    pct = []
    for s in present:
        pool = np.array([g for q, g in d.peptides.items() if len(q) == len(s)])
        pct.append(float((pool < d.peptides[s]).mean()))
    print(f"observed peptides: {len(obs)}; subsequences of the proteins (length <= {a.lmax}): {len(inprot)}; predicted at all by {','.join(a.enzymes)} at DH {a.dh}: {len(present)}")
    if pct:
        print(f"median percentile of predicted amount among same-length peptides: {np.median(pct):.2f}")
    print(f"AUC (observed vs not observed, same length): {auc_observed_vs_rest(d, present, a.lmax):.3f}")
    if inten:
        from scipy.stats import spearmanr
        xs = [(d.peptides[s], inten[s]) for s in present if s in inten]
        if len(xs) > 4:
            print("Spearman (predicted amount vs intensity):", round(float(spearmanr(*zip(*xs)).statistic), 3), f"n={len(xs)}")


if __name__ == "__main__":
    main()
