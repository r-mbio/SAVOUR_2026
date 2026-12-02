#!/usr/bin/env python
"""Prepare real binding-pocket inputs for docking from the co-crystal structures.

For each receptor template the bound co-crystal ligand defines the pocket:
  casr            5K5S   L-Trp in the Venus-flytrap amino-acid site (chain A, resi 701)
  t1r1_t1r3       5X2M   L-Gln in the T1R2a Venus-flytrap (chain A, resi 951; medaka homolog template)
  sweet_t1r2_t1r3 5X2M   same template
  t2r             8RQL   flufenamic acid in TAS2R14 (chain R, resi 401)
  t2r46           7XP6   strychnine in TAS2R46 (chain R, resi 501)

Outputs data/receptors/pockets/<receptor>_pocket.pdb (protein residues with any atom within RADIUS of the
ligand centre, waters/glycans/ions/G-protein chains removed), <receptor>_ref_ligand.pdb (the co-crystal
ligand, used for gnina --autobox_ligand and as a re-docking control) and pockets.json.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent / "data" / "receptors"
OUT = ROOT / "pockets"
RADIUS = 26.0

SPEC = {
    "casr": dict(src="casr_binding_site.pdb", resname="TRP", chain="A", resi="701", pocket_chain=None,
                 pdb="5K5S", ligand="L-Trp"),
    "t1r1_t1r3": dict(src="t1r1_t1r3_binding_site.pdb", resname="GLN", chain="A", resi="951", pocket_chain=None,
                      pdb="5X2M", ligand="L-Gln"),
    "sweet_t1r2_t1r3": dict(src="t1r1_t1r3_binding_site.pdb", resname="GLN", chain="A", resi="951", pocket_chain=None,
                            pdb="5X2M", ligand="L-Gln"),
    "t2r": dict(src="t2r_binding_site.pdb", resname="FLF", chain="R", resi="401", pocket_chain="R",
                pdb="8RQL", ligand="flufenamic acid"),
    "t2r46": dict(src="t2r46_binding_site.pdb", resname="SY9", chain="R", resi="501", pocket_chain="R",
                  pdb="7XP6", ligand="strychnine"),
}


def xyz(line):
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def main():
    OUT.mkdir(exist_ok=True)
    meta = {}
    cache = {}
    for rec, sp in SPEC.items():
        lines = cache.setdefault(sp["src"], (ROOT / sp["src"]).read_text().splitlines())
        lig = [l for l in lines if l.startswith("HETATM") and l[17:20].strip() == sp["resname"]
               and l[21] == sp["chain"] and l[22:26].strip() == sp["resi"]]
        if not lig:
            raise SystemExit(f"{rec}: ligand {sp['resname']} {sp['chain']}{sp['resi']} not found")
        pts = [xyz(l) for l in lig]
        c = tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))
        keep_res = set()
        atoms = []
        for l in lines:
            if not l.startswith("ATOM"):
                continue
            if sp["pocket_chain"] and l[21] != sp["pocket_chain"]:
                continue
            atoms.append(l)
            x, y, z = xyz(l)
            if math.dist((x, y, z), c) <= RADIUS:
                keep_res.add((l[21], l[22:27]))
        pocket = [l for l in atoms if (l[21], l[22:27]) in keep_res]
        (OUT / f"{rec}_pocket.pdb").write_text("\n".join(pocket) + "\nEND\n")
        (OUT / f"{rec}_ref_ligand.pdb").write_text("\n".join(lig) + "\nEND\n")
        # pocket-lining residues within 6 A of the ligand (for reporting / pose checks)
        lining = sorted({(l[21], l[17:20].strip(), l[22:26].strip()) for l in pocket
                         if min(math.dist(xyz(l), p) for p in pts) <= 6.0}, key=lambda t: (t[0], int(t[2])))
        meta[rec] = {"pdb": sp["pdb"], "ligand": sp["ligand"], "center": [round(v, 2) for v in c],
                     "radius": RADIUS, "n_pocket_atoms": len(pocket), "n_ligand_atoms": len(lig),
                     "lining_residues": [f"{n}{i}" for _, n, i in lining]}
        print(rec, meta[rec]["center"], len(pocket), "atoms;", len(lining), "lining residues")
    (OUT / "pockets.json").write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
