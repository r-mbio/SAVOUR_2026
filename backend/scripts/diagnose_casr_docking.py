#!/usr/bin/env python
"""EXPLORATORY diagnostics (not pre-registered) for the CaSR gamma-Glu docking test: do charged (zwitterionic) ligands and deeper search change the result?
   python scripts/diagnose_casr_docking.py --variant charged|deep|charged_deep [--scoring vina]"""
import argparse, json, os, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND)); sys.path.insert(0, str(BACKEND / "scripts"))
from core.cuda_env import ensure_cudnn  # noqa: E402
ensure_cudnn()
import validate_casr_published as v  # noqa: E402
OUT = BACKEND / "results" / "validation" / "casr_published"
CH = {"D": "CC(=O)[O-]", "E": "CCC(=O)[O-]", "K": "CCCC[NH3+]", "R": "CCCNC(N)=[NH2+]"}


def charged_smiles(rest):
    old = dict(v.R); v.R.update(CH)
    try:
        s = v.gamma_smiles(rest)
    finally:
        v.R.clear(); v.R.update(old)
    s = s.replace("N[C@@H](C(=O)O)CCC(=O)", "[NH3+][C@@H](C(=O)[O-])CCC(=O)", 1)
    return s[:-1] + "[O-]" if s.endswith("C(=O)O") else s


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--variant", required=True); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--scoring", default=None)
    a = ap.parse_args()
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from modules.docking.gnina_wrapper import GninaDocking
    g = GninaDocking(gpu_backend_mode="off")
    charged = "charged" in a.variant
    if "deep" in a.variant:
        g.gnina_exhaustiveness = 32
    g.scoring = a.scoring
    smi = {"gE" + r: (charged_smiles(r) if charged else v.gamma_smiles(r)) for r, _ in v.DATA}

    def build(key):
        m0 = Chem.MolFromSmiles(smi[key]); mol = Chem.AddHs(m0); p = AllChem.ETKDGv3(); p.randomSeed = 42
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
        return path, m0.GetNumHeavyAtoms()
    GninaDocking._build_ligand = staticmethod(build)

    def one(key):
        r = g.dock_peptide(key, "casr")
        return key, {"affinity": r.affinity_score if r.success else None, "ok": bool(r.success), "cnn_pose": r.cnn_score, "cnn_affinity": r.cnn_affinity,
                     "centroid_dev": r.rmsd, "poses_in_pocket": r.poses_in_pocket}
    with ThreadPoolExecutor(a.workers) as ex:
        res = dict(ex.map(one, smi))
    rows = [{"peptide": "gE" + r, "uM": u, "heavy": Chem.MolFromSmiles(smi["gE" + r]).GetNumHeavyAtoms(), **res["gE" + r]} for r, u in v.DATA]
    tag = a.variant + (f"_{a.scoring}" if a.scoring else "")
    (OUT / f"diag_{tag}.json").write_text(json.dumps({"variant": tag, "rows": rows}, indent=1))
    print(tag, sum(r["ok"] for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()
