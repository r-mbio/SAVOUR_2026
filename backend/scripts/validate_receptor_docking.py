"""Redocking validation of every ligand-defined (T1) receptor pocket: dock the structure's own bound ligand back and measure the heavy-atom RMSD to the real pose.

    python scripts/validate_receptor_docking.py       # writes results/validation/receptor_redocking/{result.json,report.md}

Success = the top-ranked pose within 2.0 A of the crystal/cryo-EM pose (the usual criterion); we also report the closest of all poses. The ligand SMILES come from the RCSB chemical component
dictionary (data/receptors/ligands.json); the reference pose is the ligand atoms of the structure with bond orders assigned from that SMILES."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np                                                    # noqa: E402
from rdkit import Chem                                                # noqa: E402
from rdkit.Chem import AllChem                                        # noqa: E402

from modules.receptors.panel import PanelDocker, ligands, tiers       # noqa: E402


def crystal_mol(key, smiles):
    ref_pdb = ROOT / "data/receptors/pockets" / f"{key}_ref_ligand.pdb"
    probe = Chem.MolFromPDBFile(str(ref_pdb), sanitize=False, removeHs=False, proximityBonding=True)
    tmpl = Chem.MolFromSmiles(smiles)
    if probe is None or tmpl is None:
        return None
    try:
        probe = Chem.RemoveHs(AllChem.AssignBondOrdersFromTemplate(tmpl, probe), sanitize=False)
        Chem.SanitizeMol(probe)
        return probe
    except Exception:
        return None


def main():
    L = ligands()["crystal"]; T = tiers()
    d = PanelDocker()
    rows = []
    for gene, rec in T.items():
        key = f"rx_{gene.lower()}"
        if rec.get("tier") != "T1" or key not in L or not L[key].get("smiles"):
            continue
        ref = crystal_mol(key, L[key]["smiles"])
        if ref is None:
            rows.append({"gene": gene, "ligand": L[key]["comp_id"], "status": "reference pose could not be rebuilt (missing atoms or bond-order assignment failed)"}); print(gene, "no reference", flush=True); continue
        r = d.dock_smiles(L[key]["comp_id"], L[key]["smiles"], key, exhaustiveness=16, ref_mol=ref)
        row = {"gene": gene, "pdb": L[key]["pdb"], "ligand": L[key]["comp_id"], "name": L[key]["name"], "heavy_atoms": ref.GetNumHeavyAtoms(), "docked": bool(r and r.success)}
        if r and r.success:
            row.update(affinity=r.affinity_score, cnn_score=r.cnn_score, rmsd_top1=r.pose_rmsd_top1, rmsd_best=r.pose_rmsd_best)
        else:
            row["failure"] = getattr(r, "failure_reason", "no result")
        rows.append(row); print(gene, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items() if k in ("heavy_atoms", "affinity", "rmsd_top1", "rmsd_best", "failure")}, flush=True)
    ok = [r for r in rows if r.get("rmsd_top1") is not None]
    summ = {"n_ligand_pockets": len(rows), "n_docked_with_reference": len(ok), "top1_within_2A": int(sum(r["rmsd_top1"] <= 2.0 for r in ok)), "best_within_2A": int(sum(r["rmsd_best"] <= 2.0 for r in ok)),
            "median_rmsd_top1": float(np.median([r["rmsd_top1"] for r in ok])) if ok else None}
    out = {"summary": summ, "rows": rows}
    dd = ROOT / "results/validation/receptor_redocking"; dd.mkdir(parents=True, exist_ok=True)
    if not ok and (dd / "result.json").exists():
        print("SKIPPED: no ligand could be docked (is GNINA installed and SAVOURY_DOCKING=1 set?). The existing result was kept, not overwritten.", flush=True)
        return
    (dd / "result.json").write_text(json.dumps(out, indent=1))
    md = ["# Redocking of each reference ligand into its own pocket", "", f"Top-ranked pose within 2 A of the real pose: {summ['top1_within_2A']} of {summ['n_docked_with_reference']} (closest of all poses: {summ['best_within_2A']}). Median top-1 RMSD "
          f"{summ['median_rmsd_top1']:.1f} A." if ok else "No redocking completed.", "", "| receptor | structure | ligand | heavy atoms | score (kcal/mol) | CNN pose score | top-1 RMSD (A) | best-pose RMSD (A) |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        if r.get("rmsd_top1") is not None:
            md.append(f"| {r['gene']} | {r['pdb']} | {r['name'][:38]} | {r['heavy_atoms']} | {r['affinity']:.1f} | {r['cnn_score']:.2f} | {r['rmsd_top1']:.1f} | {r['rmsd_best']:.1f} |")
        else:
            md.append(f"| {r['gene']} | {r.get('pdb', '')} | {r.get('ligand', '')} | | | | | {r.get('failure') or r.get('status', '')} |")
    md += ["", "Redocking tests whether the pocket and the docking setup can reproduce a known pose; it does not show that the docking score predicts activity for new ligands. Flexible ligands (long lipids, glycosides) are expected to do worse."]
    (dd / "report.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
