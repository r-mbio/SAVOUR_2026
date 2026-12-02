"""Collect the ligands used to test the receptor pockets: known agonists/antagonists by name (PubChem) and the bound ligands of the reference structures by chemical-component id (RCSB).

    python -I scripts/build_receptor_ligands.py     # needs network; writes data/receptors/ligands.json

Nothing is typed in: SMILES come from PubChem (compound by name, first hit; CID recorded) and from the RCSB chemical component dictionary (isomeric SMILES of the component)."""
from __future__ import annotations

import json
import sys
import time
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_receptor_registry import get                        # noqa: E402
from modules.receptors.targets import TARGETS                   # noqa: E402


def pubchem(name):
    try:
        d = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(name)}/property/IsomericSMILES,CanonicalSMILES,MolecularWeight/JSON")
        p = d["PropertyTable"]["Properties"][0]
        return {"name": name, "cid": p["CID"], "smiles": p.get("IsomericSMILES") or p.get("SMILES") or p.get("CanonicalSMILES"), "mw": float(p["MolecularWeight"]), "source": "PubChem"}
    except Exception as e:
        return {"name": name, "error": f"{type(e).__name__}: {e}"}


def rcsb_comp(cid):
    try:
        d = get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{cid}")
        desc = d.get("rcsb_chem_comp_descriptor") or {}
        return {"comp_id": cid, "name": (d.get("chem_comp") or {}).get("name", ""), "smiles": desc.get("SMILES_stereo") or desc.get("SMILES") or desc.get("smiles_stereo") or desc.get("smiles"), "mw": (d.get("chem_comp") or {}).get("formula_weight"), "source": "RCSB chemical component"}
    except Exception as e:
        return {"comp_id": cid, "error": f"{type(e).__name__}: {e}"}


def main():
    out = {"controls": {}, "crystal": {}}
    names = sorted({n for t in TARGETS for n in t.controls})
    for n in names:
        out["controls"][n] = pubchem(n); time.sleep(0.25)
        print("PubChem", n, out["controls"][n].get("cid") or out["controls"][n].get("error"), flush=True)
    pj = json.loads((ROOT / "data/receptors/pockets/pockets.json").read_text())
    for k, v in pj.items():
        if k.startswith("rx_") and not v.get("pseudo_ligand") and v.get("ligand"):
            out["crystal"][k] = {"pdb": v["pdb"], **rcsb_comp(v["ligand"])}; time.sleep(0.2)
            print("RCSB", k, v["ligand"], out["crystal"][k].get("name", out["crystal"][k].get("error"))[:50], flush=True)
    (ROOT / "data/receptors/ligands.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
