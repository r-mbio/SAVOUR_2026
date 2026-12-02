"""
Decoy calibration for docking scores.

Raw GNINA scores depend strongly on ligand size, so a peptide's affinity means little on its own. For every
pocket, ``data/docking/calibration.json`` stores the scores of length-matched random food-protein fragments
(decoys, scripts/build_docking_calibration.py) in three length buckets. A peptide's structural score is the
share of decoys of the same bucket that it beats (0..1), for the Vina-type affinity and the CNN affinity.
Without a table (or outside 2-8 residues) no structural score is produced and callers fall back to the
pharmacophore-only score.
"""
from __future__ import annotations

import json
import threading
from pathlib import Path
from typing import Dict, Optional

import numpy as np

_PATH = Path(__file__).resolve().parent.parent.parent / "data" / "docking" / "calibration.json"
_BUCKETS = (("2-3", 2, 3), ("4-5", 4, 5), ("6-8", 6, 8))
_lock = threading.Lock()
_cache: Dict[str, object] = {}


def _load() -> Optional[dict]:
    with _lock:
        if "d" not in _cache:
            try:
                _cache["d"] = json.loads(_PATH.read_text()) if _PATH.exists() else None
            except Exception:
                _cache["d"] = None
        return _cache["d"]  # type: ignore[return-value]


def available() -> bool:
    return _load() is not None


def meta() -> Optional[dict]:
    d = _load()
    return d.get("meta") if d else None


def bucket_for(length: int) -> Optional[str]:
    for name, lo, hi in _BUCKETS:
        if lo <= length <= hi:
            return name
    return None


def structural_score(receptor: str, length: int, affinity: float, cnn_affinity: float) -> Optional[dict]:
    """{'score': 0..1, 'pct_affinity', 'pct_cnn', 'n_decoys'} or None if not calibratable."""
    d = _load()
    b = bucket_for(length)
    if d is None or b is None:
        return None
    rec = d["receptors"].get(receptor) or d["receptors"].get({"sweet_t1r2_t1r3": "t1r1_t1r3"}.get(receptor, ""))
    if not rec or b not in rec["buckets"]:
        return None
    bk = rec["buckets"][b]
    aff = np.asarray(bk["affinity"], dtype=float)        # kcal/mol, more negative = better
    cnn = np.asarray(bk["cnn_affinity"], dtype=float)    # higher = better
    if len(aff) < 8:
        return None
    pct_aff = float((aff > affinity).mean())             # share of decoys that bind worse
    pct_cnn = float((cnn < cnn_affinity).mean())
    return {"score": round(0.5 * pct_aff + 0.5 * pct_cnn, 4), "pct_affinity": round(pct_aff, 4),
            "pct_cnn": round(pct_cnn, 4), "n_decoys": int(len(aff))}


def control_summary() -> Optional[list]:
    """Re-docking of each template's co-crystal ligand (positive control) with its position among the decoys of the
    smallest length class (ligands have 9-25 heavy atoms, comparable to di/tri-peptides)."""
    d = _load()
    if d is None:
        return None
    rows = []
    for rec, v in d["receptors"].items():
        c = v.get("control") or {}
        if not c.get("success"):
            rows.append({"receptor": rec, "ok": False, "reason": c.get("reason", "failed")})
            continue
        bk = v["buckets"].get("2-3")
        pct = None
        if bk and len(bk["affinity"]) >= 8:
            pct = round(0.5 * float((np.asarray(bk["affinity"]) > c["affinity"]).mean())
                        + 0.5 * float((np.asarray(bk["cnn_affinity"]) < c["cnn_affinity"]).mean()), 3)
        rows.append({"receptor": rec, "ok": True, "affinity": c["affinity"], "cnn_score": c["cnn_score"],
                     "cnn_affinity": c["cnn_affinity"], "centroid_dev_A": c["centroid_dev_A"],
                     "percentile_vs_decoys": pct, "n_decoy_failed": v.get("n_failed")})
    return rows
