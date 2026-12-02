"""
Literature knowledge base for discovery: exact-match lookup of candidate peptides against
the curated seed databases (kokumi / umami / bitter / sweet), plus a small set of
reference peptides used by heuristic axes.

A peptide that matches here is reported as evidence="literature"; everything else is a
prediction. The seed files are the project's own curated tables, loaded read-only.
"""
from __future__ import annotations
import csv
import threading
from pathlib import Path
from typing import Dict, List, Tuple

_SEED_DIR = Path(__file__).resolve().parent.parent.parent / "data" / "seed"
_FILES = {
    "kokumi": "known_kokumi_peptides.csv",
    "umami": "known_umami_peptides.csv",
    "bitter": "known_bitter_peptides.csv",
    "sweet": "known_sweet_peptides.csv",
}
_EXTRA_SWEET = "known_sweet_peptides_biopep.csv"

# Beefy-meaty / "delicious" octapeptide KGDEESLA from beef papain hydrolysate
# (Yamasaki & Maekawa 1978, Agric. Biol. Chem. 42:1761). Used only as a weak similarity
# reference for the heuristic "meaty" axis, never as a ground-truth label.
MEATY_REFERENCE_PEPTIDES: Tuple[str, ...] = ("KGDEESLA",)

_lock = threading.Lock()
_DB: Dict[str, List[Tuple[str, str]]] | None = None


def _load_file(path: Path, label: str, db: Dict[str, List[Tuple[str, str]]]) -> None:
    if not path.exists():
        return
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            seq = (row.get("sequence") or "").strip().upper()
            if not seq or not seq.isalpha():
                continue
            ref = (row.get("reference") or row.get("source") or "").strip()
            db.setdefault(seq, []).append((label, ref[:160]))


def load_known_peptides(seed_dir: Path | None = None) -> Dict[str, List[Tuple[str, str]]]:
    """sequence -> [(label, reference), ...]"""
    global _DB
    with _lock:
        if _DB is not None and seed_dir is None:
            return _DB
        base = seed_dir or _SEED_DIR
        db: Dict[str, List[Tuple[str, str]]] = {}
        for label, fname in _FILES.items():
            _load_file(base / fname, label, db)
        _load_file(base / _EXTRA_SWEET, "sweet", db)
        if seed_dir is None:
            _DB = db
        return db


def lookup(sequence: str) -> Tuple[List[str], List[str]]:
    """Return (labels, references) for an exact sequence match (deduplicated, ordered)."""
    entries = load_known_peptides().get(sequence.upper(), [])
    labels = list(dict.fromkeys(l for l, _ in entries))
    refs = list(dict.fromkeys(r for _, r in entries if r))[:3]
    return labels, refs


def longest_common_substring(a: str, b: str) -> int:
    best = 0
    prev = [0] * (len(b) + 1)
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        for j in range(1, len(b) + 1):
            if a[i - 1] == b[j - 1]:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best:
                    best = cur[j]
        prev = cur
    return best


def meaty_reference_similarity(sequence: str) -> float:
    """0..1: share of the peptide covered by its longest run shared with a meaty
    reference peptide; runs shorter than 3 residues count as no similarity."""
    best = 0.0
    for ref in MEATY_REFERENCE_PEPTIDES:
        lcs = longest_common_substring(sequence.upper(), ref)
        if lcs >= 3:
            best = max(best, lcs / min(len(sequence), len(ref)))
    return min(1.0, best)
