"""Chemistry (SMILES-derived) member of the taste_v3 scorers and its fusion with the ESM-2 sequence model.

A peptide of standard residues is converted to a molecule (RDKit), from which three feature blocks are computed: RDKit 2-D descriptors, MACCS keys and a
Morgan count fingerprint (radius 2, 2048). A chemistry model (logistic regression or random forest on one of the blocks, chosen on validation) is fused with the
sequence model by averaging standardised logits, so the fused score stays continuous (no rank ties at the top of the list) and is a monotone map of a single number.
Evidence: scripts/smiles_experiment.py, docs/PEPTIDE_DISCOVERY.md section 2b.
"""
from __future__ import annotations

from typing import Dict, Sequence

import numpy as np

N_MORGAN = 2048
_EPS = 1e-3


def _desc_list():
    from rdkit.Chem.Descriptors import descList
    return descList


def chem_blocks(seq: str) -> Dict[str, np.ndarray]:
    """{'desc','maccs','morgan'} feature blocks for one sequence (float32)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSequence(seq)
    if m is None:
        raise ValueError(f"cannot build a molecule from {seq!r}")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=N_MORGAN)
    v = []
    for _, f in _desc_list():
        try:
            v.append(float(f(m)))
        except Exception:
            v.append(0.0)
    desc = np.clip(np.nan_to_num(np.array(v, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0), -1e5, 1e5).astype(np.float32)
    return {"desc": desc, "maccs": np.array(list(MACCSkeys.GenMACCSKeys(m)), dtype=np.float32),
            "morgan": np.log1p(gen.GetCountFingerprintAsNumPy(m).astype(np.float32))}


def chem_matrix(seqs: Sequence[str], blocks: str) -> np.ndarray:
    """Stack the requested blocks ('desc', 'morgan' or 'all' = desc + maccs + morgan) for many sequences."""
    order = {"desc": ("desc",), "morgan": ("morgan",), "all": ("desc", "maccs", "morgan")}[blocks]
    rows = []
    for s in seqs:
        b = chem_blocks(s)
        rows.append(np.concatenate([b[k] for k in order]))
    return np.stack(rows)


def logit(p):
    p = np.clip(np.asarray(p, dtype=np.float64), _EPS, 1 - _EPS)
    return np.log(p / (1 - p))


def fit_fusion_reference(p_seq_val, p_chem_val) -> Dict[str, float]:
    """Mean / std of the logits on the validation rows, stored with the bundle."""
    a, b = logit(p_seq_val), logit(p_chem_val)
    return {"seq_mu": float(a.mean()), "seq_sd": float(a.std() + 1e-9), "chem_mu": float(b.mean()), "chem_sd": float(b.std() + 1e-9)}


def fuse(p_seq, p_chem, ref: Dict[str, float]):
    """Average of the standardised logits mapped back to (0, 1)."""
    z = 0.5 * (logit(p_seq) - ref["seq_mu"]) / ref["seq_sd"] + 0.5 * (logit(p_chem) - ref["chem_mu"]) / ref["chem_sd"]
    return 1.0 / (1.0 + np.exp(-z))


def bundle_proba(bundle: dict, X_esm_lit: np.ndarray, seqs: Sequence[str]) -> np.ndarray:
    """Score rows with a stored taste bundle; X_esm_lit = [ESM-2 mean embedding | literature features] (unscaled). Handles bundles with and without a chemistry member."""
    Z = bundle["scaler"].transform(X_esm_lit)
    if bundle.get("pca") is not None:
        Z = bundle["pca"].transform(Z)
    p = bundle["model"].predict_proba(Z)[:, 1]
    c = bundle.get("chem")
    if not c:
        return p
    Xc = chem_matrix(seqs, c["blocks"])
    pc = c["model"].predict_proba(c["scaler"].transform(Xc) if c.get("scaler") is not None else Xc)[:, 1]
    return fuse(p, pc, c["ref"])
