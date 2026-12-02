"""Add a human sweet-receptor pocket (T1R2/T1R3, PDB 9UTC, sucralose bound, VFT domains, cryo-EM 3.33 A, 2025) to the pocket set.

Receptor key: t1r2_t1r3_human. Not part of the production panel; used by scripts/docking_human_sweet.py to test whether an
experimental human structure changes the docking result obtained with the medaka 5X2M template. The ligand (sucralose) is
deposited as two residues of chain C (RRY, RRJ); both define the pocket centre. Pocket residues: chains A and B within RADIUS of it.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent / "data" / "receptors"
OUT = ROOT / "pockets"
RADIUS = 26.0
REC = "t1r2_t1r3_human"


def xyz(line):
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


lines = (ROOT / "human_sweet_9UTC.pdb").read_text().splitlines()
lig = [l for l in lines if l.startswith("HETATM") and l[21] == "C" and l[17:20].strip() in ("RRY", "RRJ")]
assert lig, "sucralose residues not found"
pts = [xyz(l) for l in lig]
c = tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))
atoms = [l for l in lines if l.startswith("ATOM") and l[21] in "AB"]
keep = {(l[21], l[22:27]) for l in atoms if math.dist(xyz(l), c) <= RADIUS}
pocket = [l for l in atoms if (l[21], l[22:27]) in keep]
(OUT / f"{REC}_pocket.pdb").write_text("\n".join(pocket) + "\nEND\n")
(OUT / f"{REC}_ref_ligand.pdb").write_text("\n".join(lig) + "\nEND\n")
lining = sorted({(l[21], l[17:20].strip(), l[22:26].strip()) for l in pocket if min(math.dist(xyz(l), p) for p in pts) <= 6.0},
                key=lambda t: (t[0], int(t[2])))
meta = json.loads((OUT / "pockets.json").read_text())
meta[REC] = {"pdb": "9UTC", "ligand": "sucralose", "center": [round(v, 2) for v in c], "radius": RADIUS,
             "n_pocket_atoms": len(pocket), "n_ligand_atoms": len(lig), "lining_residues": [f"{n}{i}" for _, n, i in lining]}
(OUT / "pockets.json").write_text(json.dumps(meta, indent=1))
print(REC, meta[REC]["center"], len(pocket), "pocket atoms,", len(lig), "ligand atoms,", len(lining), "lining residues")
