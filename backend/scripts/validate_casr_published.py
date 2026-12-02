#!/usr/bin/env python
"""Dock gamma-glutamyl peptides into the CaSR pocket and compare with published human-CaSR activity (Ohsu 2010 Table 1). Protocol:
results/validation/casr_published/PROTOCOL.md (fixed before docking).   python scripts/validate_casr_published.py [--workers 4]"""
import argparse, hashlib, json, sys, tempfile, os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402
ensure_cudnn()
OUT = BACKEND / "results" / "validation" / "casr_published"

R = {"A": "C", "V": "C(C)C", "L": "CC(C)C", "I": "[C@@H](C)CC", "T": "[C@@H](C)O", "S": "CO", "C": "CS", "M": "CCSC", "Q": "CCC(N)=O", "N": "CC(N)=O",
     "D": "CC(=O)O", "E": "CCC(=O)O", "K": "CCCCN", "R": "CCCNC(N)=N", "H": "Cc1c[nH]cn1", "F": "Cc1ccccc1", "Y": "Cc1ccc(O)cc1", "W": "Cc1c[nH]c2ccccc12"}
# (name, residues after gamma-Glu, minimum effective concentration uM in oocytes)
DATA = [("G", 1000), ("M", 500), ("S", 300), ("L", 100), ("I", 100), ("A", 50), ("T", 50), ("V", 10), ("C", 3),
        ("VV", 1000), ("VE", 1000), ("VK", 1000), ("VR", 1000), ("VD", 1000), ("VM", 1000), ("VT", 1000), ("LG", 300), ("TG", 300), ("PG", 300), ("VA", 300),
        ("IG", 100), ("VH", 100), ("VF", 30), ("VS", 30), ("VP", 30), ("VN", 30), ("CG", 3), ("AG", 10), ("SG", 10), ("VQ", 10), ("VC", 10), ("VG", 0.1)]


def frag(a, last):
    if a == "G":
        body = "NCC(=O)"
    elif a == "P":
        body = "N1CCC[C@H]1C(=O)"
    else:
        body = f"N[C@@H]({R[a]})C(=O)"
    return body + ("O" if last else "")


def gamma_smiles(rest):
    return "N[C@@H](C(=O)O)CCC(=O)" + "".join(frag(a, i == len(rest) - 1) for i, a in enumerate(rest))


def check_builder():
    """The SMILES builder must reproduce RDKit's own peptide for the normal alpha-linked case."""
    from rdkit import Chem
    for seq in ("VG", "AIT", "KPH", "WYF", "CMS", "QNR", "DEL"):
        s = "".join(frag(a, i == len(seq) - 1) for i, a in enumerate(seq))
        a = Chem.MolToSmiles(Chem.MolFromSmiles(s)); b = Chem.MolToSmiles(Chem.MolFromSequence(seq))
        assert a == b, (seq, a, b)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=4); a = ap.parse_args()
    check_builder()
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from modules.docking.gnina_wrapper import GninaDocking
    g = GninaDocking(gpu_backend_mode="off")
    if not g.use_gnina:
        raise SystemExit("GNINA unavailable")
    smi = {"gE" + r: gamma_smiles(r) for r, _ in DATA}

    def build(key):
        heavy = Chem.MolFromSmiles(smi[key]).GetNumHeavyAtoms(); mol = Chem.AddHs(Chem.MolFromSmiles(smi[key]))
        p = AllChem.ETKDGv3(); p.randomSeed = 42
        if AllChem.EmbedMolecule(mol, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, p) != 0:
                return None
        try:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        except Exception:
            pass
        fd, path = tempfile.mkstemp(suffix=".sdf", prefix="gnina_ligand_"); os.close(fd)
        w = Chem.SDWriter(path); w.write(mol); w.close()
        return path, heavy
    GninaDocking._build_ligand = staticmethod(build)       # gamma-linked peptides cannot be built from a plain sequence
    def one(key):
        r = g.dock_peptide(key, "casr")
        return key, {"affinity": r.affinity_score if r.success else None, "ok": bool(r.success), "fail": r.failure_reason,
                     "poses_in_pocket": getattr(r, "poses_in_pocket", None), "heavy": getattr(r, "heavy_atoms", None)}
    with ThreadPoolExecutor(a.workers) as ex:
        res = dict(ex.map(one, smi))
    rows = [{"peptide": "gE" + r, "smiles": smi["gE" + r], "uM": u, "heavy": Chem.MolFromSmiles(smi["gE" + r]).GetNumHeavyAtoms(), **res["gE" + r]} for r, u in DATA]
    (OUT / "docking.json").write_text(json.dumps({"protocol_sha256": hashlib.sha256((OUT / "PROTOCOL.md").read_bytes()).hexdigest(), "rows": rows}, indent=1))
    print(sum(r["ok"] for r in rows), "of", len(rows), "docked")


if __name__ == "__main__":
    main()
