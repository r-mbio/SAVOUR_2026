"""Novelty of a peptide relative to the curated taste-peptide table, judged against random protein fragments of the same length.

A 3-mer is always close to SOME 3-mer in a table of ~1,700 peptides, so similarity is compared with a chance distribution
(random fragments from the calibration table), and sub-/super-string and scramble relations carry their chance rates."""
from __future__ import annotations

import csv
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

BASE = Path(__file__).resolve().parent.parent.parent


def lev(a: str, b: str) -> int:
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def sim(a: str, b: str) -> float:
    return 1.0 - lev(a, b) / max(len(a), len(b))


@lru_cache(maxsize=1)
def known_table() -> Tuple[Dict[str, frozenset], Dict[int, tuple]]:
    pos: Dict[str, set] = defaultdict(set)
    for r in csv.DictReader(open(BASE / "data" / "peptides" / "taste_master.csv")):
        if r["label"] == "1":
            pos[r["sequence"]].add(r["task"])
    by_len: Dict[int, List[str]] = defaultdict(list)
    for k in sorted(pos):
        by_len[len(k)].append(k)
    return {k: frozenset(v) for k, v in pos.items()}, {L: tuple(v) for L, v in by_len.items()}


def nearest(seq: str) -> Tuple[float, str]:
    known, by_len = known_table()
    best = (-1.0, "")
    for L in range(max(2, len(seq) - 3), len(seq) + 4):
        for k in by_len.get(L, ()):
            if abs(len(k) - len(seq)) / max(len(k), len(seq)) > 0.5:
                continue
            s_ = sim(seq, k)
            if s_ > best[0]:
                best = (s_, k)
    return best


def relation(seq: str) -> Tuple[List[str], List[str]]:
    known, _ = known_table()
    sub = [k for k in known if k != seq and min(len(k), len(seq)) >= 3 and (k in seq or seq in k)]   # >= 3 residues shared, else any dipeptide "matches"
    scr = [k for k in known if k != seq and len(k) == len(seq) and sorted(k) == sorted(seq)]
    return sub, scr


@lru_cache(maxsize=32)
def chance(length: int, n: int = 250) -> Tuple[tuple, float, float]:
    """(nearest-known similarities of random fragments, share that are sub/superstrings, share that are scrambles)."""
    known, _ = known_table()
    z = np.load(BASE / "data" / "background" / "background_windows.npz", allow_pickle=False)
    pool = [str(s) for s in z["seqs"] if len(str(s)) == length and str(s) not in known]
    if not pool:
        return (0.0,), 0.0, 0.0
    rng = np.random.RandomState(0)
    pick = [pool[i] for i in rng.choice(len(pool), min(n, len(pool)), replace=False)]
    sims = tuple(nearest(s)[0] for s in pick)
    rel = [relation(s) for s in pick]
    return sims, float(np.mean([bool(r[0]) for r in rel])), float(np.mean([bool(r[1]) for r in rel]))


CLASSES = ["known (exact literature match)", "scramble of a known peptide", "sub/superstring of a known peptide",
           "close to a known peptide (beyond chance)", "novel (similarity within chance)"]


def classify(seq: str) -> dict:
    known, _ = known_table()
    ns, nk = nearest(seq)
    sub, scr = relation(seq)
    sims, _, _ = chance(len(seq))
    p_chance = float((np.array(sims) >= ns).mean())
    if seq in known:
        cls = CLASSES[0]
    elif scr:
        cls = CLASSES[1]
    elif sub:
        cls = CLASSES[2]
    elif ns >= 0.75 and p_chance < 0.05:
        cls = CLASSES[3]
    else:
        cls = CLASSES[4]
    return {"sequence": seq, "length": len(seq), "novelty_class": cls, "nearest_known": nk, "nearest_similarity": round(ns, 3),
            "nearest_known_tastes": ";".join(sorted(known.get(nk, ()))), "p_chance_similarity": round(p_chance, 3),
            "related_known": ";".join(sorted(sub + scr)[:3]), "exact_known_tastes": ";".join(sorted(known.get(seq, ())))}
