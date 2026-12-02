"""Evidence summary for gamma-glutamyl / pyroglutamyl peptides (notation: modules/peptides/modified.py).

There is NO trained classifier here: the data contain about 80 literature-reported gamma-Glu kokumi peptides (9 CaSR-tested, the rest from KokumiPD) and no gamma-Glu negatives, so a model would
learn nothing but "has a gamma-Glu". What is reported instead is what the data do support: the SMILES, the alpha-isomer (which is expected to differ in activity and
is the natural control), and the Morgan-fingerprint similarity to the known CaSR-active gamma-Glu peptides.
"""
from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path
from typing import Dict, List

from modules.peptides import modified as MOD

_ROOT = Path(__file__).resolve().parent.parent.parent
SEED = _ROOT / "data" / "seed" / "known_modified_kokumi.csv"                                    # CaSR-tested (Ohsu 2010, Amino 2016, Ueda 1990)
KOKUMIPD = _ROOT / "data" / "peptides" / "external" / "extra" / "kokumipd_modified_kokumi.csv"   # literature-reported kokumi compounds (KokumiPD, CC-BY-4.0)


@lru_cache(maxsize=1)
def _known() -> List[Dict]:
    """Literature-reported kokumi gamma-Glu / pyroGlu peptides: the CaSR-tested seed (casr_confirmed) plus the KokumiPD entries (reported kokumi, receptor not necessarily tested)."""
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out, seen = [], set()
    for path, confirmed in ((SEED, True), (KOKUMIPD, False)):
        if not path.exists():
            continue
        for r in csv.DictReader(open(path)):
            q = r["sequence"]
            if q in seen or (confirmed and str(r.get("casr_active")).lower() != "true") or not MOD.valid(q):
                continue
            seen.add(q)
            out.append({"sequence": q, "reference": r.get("reference") or r.get("source", ""), "casr_confirmed": confirmed,
                        "fp": gen.GetFingerprint(Chem.MolFromSmiles(MOD.to_smiles(q)))})
    return out


def known_active() -> List[str]:
    """All literature-reported kokumi modified peptides."""
    return sorted({k["sequence"] for k in _known()})


def casr_confirmed() -> List[str]:
    """The subset tested on CaSR in the primary literature (positive controls of the wave-2 panel)."""
    return sorted({k["sequence"] for k in _known() if k["casr_confirmed"]})


def score_modified(seq: str) -> Dict:
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    smi = MOD.to_smiles(seq)
    fp = gen.GetFingerprint(Chem.MolFromSmiles(smi))
    sims = sorted(((DataStructs.TanimotoSimilarity(fp, k["fp"]), k["sequence"], k["reference"]) for k in _known() if k["sequence"] != seq), reverse=True)
    best = sims[0] if sims else (0.0, None, None)
    return {"sequence": seq, "smiles": smi, "alpha_isomer": MOD.alpha_isomer(seq), "known_active": seq in known_active(),
            "nearest_known_active": best[1], "nearest_reference": best[2], "tanimoto_to_nearest": round(best[0], 3),
            "evidence": ("literature-reported CaSR-active" if seq in casr_confirmed() else "literature-reported kokumi (KokumiPD)") if seq in known_active() else "similarity to known actives only; no trained model"}
