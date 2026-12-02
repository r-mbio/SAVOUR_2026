"""
Data-driven safety screens (loaded from models/safety/ when present).

 toxicity   — classifier trained on ToxinPred3 + TasToxPred (4-35 aa). Peptides shorter than
              `min_len` are outside the training domain and get no model score.
 allergen   — contiguous 6-mers shared with known allergens (FAO/WHO criterion), mined from
              AlgPred2 allergen proteins and minus 6-mers that also occur in non-allergens.

Both degrade gracefully: if the model files are missing, callers fall back to the heuristic
screens. Training code: scripts/train_safety_models.py.
"""
from __future__ import annotations
import json
import threading
from pathlib import Path
from typing import List, Optional

import numpy as np

_DIR = Path(__file__).resolve().parent.parent.parent / "models" / "safety"
_AA = "ACDEFGHIKLMNPQRSTVWY"
_IDX = {a: i for i, a in enumerate(_AA)}
_lock = threading.Lock()
_state = {"tox": None, "tox_loaded": False, "alg": None, "alg_loaded": False, "esm": None}


class IsoCalibrated:
    """A fitted classifier plus an isotonic map fitted on out-of-fold predictions."""

    def __init__(self, base, iso):
        self.base = base
        self.iso = iso

    def predict_proba(self, X):
        p = self.iso.predict(self.base.predict_proba(X)[:, 1])
        return np.column_stack([1.0 - p, p])


def composition_features(seq: str) -> np.ndarray:
    from modules.peptides.peptide_features import compute_features
    n = len(seq)
    aac = np.zeros(20, dtype=np.float32)
    for a in seq:
        aac[_IDX[a]] += 1
    aac /= n
    dpc = np.zeros(400, dtype=np.float32)
    for i in range(n - 1):
        dpc[_IDX[seq[i]] * 20 + _IDX[seq[i + 1]]] += 1
    dpc /= max(1, n - 1)
    f = compute_features(seq)
    term = np.zeros(40, dtype=np.float32)
    term[_IDX[seq[0]]] = 1
    term[20 + _IDX[seq[-1]]] = 1
    phys = np.array([n / 35.0, f.net_charge_ph7 / 10.0, f.gravy / 4.5, f.aromatic_fraction, f.aliphatic_fraction,
                     f.acidic_fraction, f.basic_fraction, f.polar_fraction, f.pro_fraction, f.cys_met_fraction],
                    dtype=np.float32)
    return np.concatenate([aac, dpc, term, phys])


def _load_tox():
    with _lock:
        if _state["tox_loaded"]:
            return _state["tox"]
        _state["tox_loaded"] = True
        path = _DIR / "toxicity_model.joblib"
        if path.exists():
            try:
                import joblib
                _state["tox"] = joblib.load(path)
            except Exception:
                _state["tox"] = None
        return _state["tox"]


def _esm_embed(seq: str) -> np.ndarray:
    import torch
    with _lock:
        if _state["esm"] is None:
            import esm as esm_lib
            model, alphabet = esm_lib.pretrained.esm2_t12_35M_UR50D()
            dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
            model.eval().to(dev)
            _state["esm"] = (model, alphabet.get_batch_converter(), dev)
        model, conv, dev = _state["esm"]
        _, _, toks = conv([("s", seq)])
        with torch.no_grad():
            rep = model(toks.to(dev), repr_layers=[12])["representations"][12]
        return rep[0, 1:1 + len(seq)].mean(0).float().cpu().numpy()


# The classifier is trained on 4-35 aa peptides (median 20, 97 % longer than 8 aa) and learned
# "Cys-rich => toxic" from venom peptides. On 4-7-mer food peptides this is a spurious shortcut
# (it flags glutathione-like kokumi peptides such as ECGG and many benign Cys-containing soy
# fragments with P > 0.7), and the held-out evidence for short peptides is thin (AUC 0.80 on 46).
# It is therefore only applied from this length upward; shorter peptides use the heuristic screen.
TOXICITY_MIN_RELIABLE_LEN = 8


def toxicity_available() -> bool:
    return _load_tox() is not None


def toxicity_probability(seq: str) -> Optional[float]:
    """Calibrated P(toxic) or None if the model is missing / the peptide is out of domain."""
    bundle = _load_tox()
    if bundle is None or not (max(bundle["min_len"], TOXICITY_MIN_RELIABLE_LEN) <= len(seq) <= bundle["max_len"]):
        return None
    try:
        comp = composition_features(seq)
        if bundle["kind"] == "esm":
            x = np.concatenate([_esm_embed(seq), comp[-10:]])
            if bundle["name"] == "hgb_esm_comp":
                x = np.concatenate([x, comp[:20]])
        else:
            x = comp
        return float(bundle["model"].predict_proba(x.reshape(1, -1))[0, 1])
    except Exception:
        return None


_NULL_PATH = _DIR / "toxicity_null.npz"
_null = {"loaded": False, "data": None}
TOXICITY_FLAG_PERCENTILE = 0.995


def _load_null():
    with _lock:
        if not _null["loaded"]:
            _null["loaded"] = True
            try:
                _null["data"] = dict(np.load(_NULL_PATH)) if _NULL_PATH.exists() else None
            except Exception:
                _null["data"] = None
        return _null["data"]


def toxicity_percentile(seq: str, p: Optional[float] = None) -> Optional[float]:
    """Share of benign random food-protein fragments of the same length that the learned model
    scores LOWER than this peptide (None if no null table or the peptide is out of domain).

    The classifier alone is not usable as a gate on food peptides: 2-4 % of benign fragments score
    P > 0.8 (venom-trained 'Cys-rich => toxic' shortcut). Only peptides that are more toxin-like
    than the vast majority of benign fragments are treated as a hazard signal."""
    p = toxicity_probability(seq) if p is None else p
    null = _load_null()
    if p is None or null is None:
        return None
    bundle = _load_tox()
    key = f"L{min(max(len(seq), 8), bundle['max_len'])}"
    arr = null.get(key)
    if arr is None:
        return None
    return float(np.searchsorted(arr, p, side="left") / len(arr))


def _load_allergen():
    with _lock:
        if _state["alg_loaded"]:
            return _state["alg"]
        _state["alg_loaded"] = True
        path = _DIR / "allergen_6mers.npz"
        if path.exists():
            try:
                _state["alg"] = np.load(path)["codes"]
            except Exception:
                _state["alg"] = None
        return _state["alg"]


def allergen_available() -> bool:
    return _load_allergen() is not None


def allergen_6mer_hits(seq: str) -> Optional[List[str]]:
    """6-mers of `seq` that match an allergen-specific 6-mer; None if the table is missing."""
    codes = _load_allergen()
    if codes is None:
        return None
    hits = []
    for i in range(len(seq) - 5):
        c = 0
        for ch in seq[i:i + 6]:
            c = c * 20 + _IDX[ch]
        j = int(np.searchsorted(codes, c))
        if j < len(codes) and codes[j] == c:
            hits.append(seq[i:i + 6])
    return hits


def metrics() -> dict:
    out = {}
    for name in ("toxicity_metrics.json", "allergen_metrics.json"):
        p = _DIR / name
        if p.exists():
            try:
                out[name.split("_")[0]] = json.loads(p.read_text())
            except Exception:
                pass
    return out
