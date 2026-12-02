"""Pocket-fit screen: does a shortlisted peptide dock into the receptor pocket, and where does its GNINA score sit?

This is supporting structural evidence for peptides chosen by the AI models. It does not rank peptides and does not say
that a peptide binds or activates the receptor: in our enrichment tests GNINA affinity did not separate known taste-active
from length-matched control peptides (paper_peptides Table 7 and Table S14). The result therefore always carries the base rate,
the share of random food-protein fragments that reach the same affinity range, so a reader can see how little "in range" proves.
"""
from __future__ import annotations

import json
import threading
from pathlib import Path
from typing import Dict, Optional

import numpy as np

from modules.docking import calibration

_PATH = Path(__file__).resolve().parent.parent.parent / "data" / "docking" / "active_reference.json"
_lock = threading.Lock()
_cache: Dict[str, object] = {}
_BUCKETS = ((2, 3), (4, 5), (6, 8))
RANGE_QUANTILE = 0.9          # "in range" = no weaker than the weakest 10 % of known actives of the same length class
MIN_ACTIVES = 8

SIZE_NOTE = "GNINA affinity follows peptide size and hydrophobicity and does not indicate taste, so compare pockets only through the rule-based profile."

CAVEAT = ("Pocket fit only: a pose in the pocket and a score in the range of known actives do not show that the peptide binds or "
          "activates the receptor. Not experimentally validated.")


def _reference() -> Optional[dict]:
    with _lock:
        if "d" not in _cache:
            try:
                _cache["d"] = json.loads(_PATH.read_text()) if _PATH.exists() else None
            except Exception:
                _cache["d"] = None
        return _cache["d"]  # type: ignore[return-value]


def _bucket(length: int) -> Optional[tuple]:
    for lo, hi in _BUCKETS:
        if lo <= length <= hi:
            return (lo, hi)
    return None


def _active_threshold(receptor: str, length: int) -> Optional[float]:
    """Affinity (kcal/mol) at the chosen quantile of known actives of the same length class; None if too few actives."""
    ref, b = _reference(), _bucket(length)
    if ref is None or b is None:
        return None
    rec = ref["receptors"].get(receptor) or ref["receptors"].get({"sweet_t1r2_t1r3": "t1r1_t1r3"}.get(receptor, ""))
    if not rec:
        return None
    a = np.array([p["affinity"] for p in rec["peptides"].values() if b[0] <= p["length"] <= b[1]], dtype=float)
    if len(a) < MIN_ACTIVES:
        return None
    return float(np.quantile(a, RANGE_QUANTILE))          # more negative = stronger, so the weak end is the high quantile


def _decoy_base_rate(receptor: str, length: int, threshold: float) -> Optional[float]:
    d = calibration._load()
    b = calibration.bucket_for(length)
    if d is None or b is None:
        return None
    rec = d["receptors"].get(receptor) or d["receptors"].get({"sweet_t1r2_t1r3": "t1r1_t1r3"}.get(receptor, ""))
    if not rec or b not in rec["buckets"]:
        return None
    aff = np.asarray(rec["buckets"][b]["affinity"], dtype=float)
    return float((aff <= threshold).mean()) if len(aff) >= MIN_ACTIVES else None


def pocket_support(receptor: str, peptide: str, gnina_ok: bool, affinity: float = 0.0, poses_in_pocket: int = 0,
                   cnn_pose_score: float = 0.0, n_contacts: int = 0) -> dict:
    """Summarise one GNINA docking run as a pocket-fit statement. Pure function: no docking is run here."""
    base = {"receptor": receptor, "peptide": peptide, "caveat": CAVEAT, "ranks_peptides": False}
    if not gnina_ok:
        return {**base, "status": "not_assessed", "text": "Not assessed: no GNINA docking result for this peptide and pocket."}
    if poses_in_pocket <= 0:
        return {**base, "status": "no_pose_in_pocket", "docks_in_pocket": False,
                "text": "No pose inside the pocket: the peptide did not dock into it in this run."}
    thr = _active_threshold(receptor, len(peptide))
    out = {**base, "docks_in_pocket": True, "affinity_kcal_mol": round(float(affinity), 2), "cnn_pose_score": round(float(cnn_pose_score), 3),
           "n_contacts": int(n_contacts)}
    if thr is None:
        return {**out, "status": "docks_no_reference", "text": "Docks in the pocket; no reference range of known actives for this length class."}
    in_range = bool(affinity <= thr)
    rate = _decoy_base_rate(receptor, len(peptide), thr)
    rate_txt = "" if rate is None else f" {round(100 * rate)} % of random fragments of this length also reach that range."
    out.update({"active_range_limit_kcal_mol": round(thr, 2), "within_active_range": in_range, "random_fragments_also_in_range": None if rate is None else round(rate, 3)})
    if in_range:
        out.update(status="docks_in_active_range", text=f"Docks in the pocket; affinity {affinity:.1f} kcal/mol is within the range of known active peptides ({thr:.1f} or stronger).{rate_txt} {SIZE_NOTE}")
    else:
        out.update(status="docks_outside_active_range", text=f"Docks in the pocket; affinity {affinity:.1f} kcal/mol is outside the range of known active peptides ({thr:.1f} or stronger).{rate_txt} {SIZE_NOTE}")
    return out


def support_from_gnina(receptor: str, peptide: str, res) -> dict:
    """Convenience wrapper for a modules.docking.gnina_wrapper.GninaResult (or None)."""
    if res is None or not getattr(res, "success", False):
        return pocket_support(receptor, peptide, False)
    return pocket_support(receptor, peptide, True, res.affinity_score, res.poses_in_pocket, res.cnn_score, len(res.contacts or []))


def compatibility_profile(scores: Dict[str, float], margin: float = 0.15) -> str:
    """One-line taste profile from the rule-based sequence-compatibility scores of the receptor panel (0-1 each).

    This, not GNINA affinity, is what shows whether a peptide looks kokumi/umami-like and not bitter-like. It is a heuristic:
    the rules were written with knowledge of the taste literature (see docs/POCKET_FIT_SCREEN.md)."""
    k, u, b = scores.get("casr"), scores.get("t1r1_t1r3"), scores.get("t2r")
    if k is None or u is None or b is None:
        return "Rule-based profile not available for the full receptor panel."
    wanted = max(k, u)
    if wanted - b >= margin:
        verdict = "favours kokumi/umami over bitter"
    elif b - wanted >= margin:
        verdict = "leans bitter"
    else:
        verdict = "no clear preference"
    return f"Rule-based profile (heuristic): kokumi {k:.2f}, umami {u:.2f}, bitter {b:.2f}; {verdict}."
