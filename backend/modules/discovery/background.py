"""
Background (null) calibration for discovery scores.

data/background/background_windows.npz holds the model scores of ~20k random windows from real
food proteomes (scripts/build_background.py). Classifier probabilities are not directly
interpretable on ordinary protein fragments (the training sets contain only taste-active
peptides), so each candidate is placed on this null distribution:

    percentile      = share of random same-length fragments scoring LOWER
    expected_hits   = how many random fragments of this length would score at least as high,
                      per 1000 windows scanned (a family-wise false-discovery guide)

Falls back gracefully (returns None) if the file has not been built.
"""
from __future__ import annotations
import json
import threading
from pathlib import Path
from typing import Dict, Optional

import numpy as np

_PATH = Path(__file__).resolve().parent.parent.parent / "data" / "background" / "background_windows.npz"
_lock = threading.Lock()
_cache: Dict[str, object] = {}


def _load():
    with _lock:
        if "d" in _cache:
            return _cache["d"]
        d = None
        if _PATH.exists():
            try:
                z = np.load(_PATH, allow_pickle=False)
                names = [str(n) for n in z["axis_names"]]
                d = {
                    "names": names,
                    "axes": z["axes"].astype(np.float32),
                    "bitter": z["bitter"].astype(np.float32),
                    "lengths": z["lengths"].astype(np.int16),
                    "meta": json.loads(str(z["meta"])),
                }
            except Exception:
                d = None
        _cache["d"] = d
        return d


def available() -> bool:
    return _load() is not None


def meta() -> Optional[dict]:
    d = _load()
    return d["meta"] if d else None


def max_length() -> int:
    """Longest peptide length the table can calibrate (0 if not built)."""
    d = _load()
    return int(d["lengths"].max()) if d is not None else 0


def _mask(d, length: int):
    lens = d["lengths"]
    if length < int(lens.min()) or length > int(lens.max()):
        return None                                    # outside the calibrated range: never extrapolate
    mask = lens == length
    if mask.sum() < 200:                               # sparse length: use the nearest populated lengths
        mask = np.abs(lens - length) <= 1
    return mask if mask.sum() >= 50 else None


def _null_target(d, weights: Dict[str, float], length: int):
    key = ("t", tuple(sorted(weights.items())), length)
    with _lock:
        hit = _cache.get(key)
    if hit is not None:
        return hit
    mask = _mask(d, length)
    if mask is None:
        return None
    cols = [d["names"].index(a) for a in weights if a in d["names"]]
    w = np.array([weights[d["names"][c]] for c in cols], dtype=np.float32)
    vals = np.sort(d["axes"][mask][:, cols] @ w)
    with _lock:
        _cache[key] = vals
    return vals


def target_percentile(weights: Dict[str, float], length: int, target: float) -> Optional[float]:
    d = _load()
    if d is None:
        return None
    null = _null_target(d, weights, length)
    if null is None:
        return None
    return float(np.searchsorted(null, target, side="left") / len(null))


def expected_chance_hits_per_1000(percentile: Optional[float]) -> Optional[float]:
    return None if percentile is None else round(1000.0 * (1.0 - percentile), 1)


def bitter_percentile(length: int, bitter: float) -> Optional[float]:
    d = _load()
    if d is None:
        return None
    mask = _mask(d, length)
    if mask is None:
        return None
    null = np.sort(d["bitter"][mask])
    return float(np.searchsorted(null, bitter, side="left") / len(null))
