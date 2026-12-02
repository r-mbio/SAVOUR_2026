"""Docking panel over the receptor registry: dock a small molecule or peptide into the pocket of any receptor with a pocket, with the evidence tier reported next to every score.

Reuses the GNINA wrapper (pocket-based docking, in-pocket pose filter) and adds small molecules from SMILES. Docking scores are size-dependent and are NOT affinities: compare a ligand with
the controls of the same receptor, never across receptors; the tier says how far to trust the pocket (T1 ligand-defined, T2 other, T3 transferred or geometric; T4 has no pocket)."""
from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Optional

from modules.docking.gnina_wrapper import GninaDocking, GninaResult, POCKET_DIR, AUTOBOX_ADD, pocket_files, pocket_meta

DATA = Path(__file__).resolve().parents[2] / "data" / "receptors"


def tiers() -> Dict[str, dict]:
    p = POCKET_DIR / "tiers.json"
    return json.loads(p.read_text()) if p.exists() else {}


def ligands() -> Dict[str, dict]:
    p = DATA / "ligands.json"
    return json.loads(p.read_text()) if p.exists() else {"controls": {}, "crystal": {}}


def build_mol(smiles: str, seed: int = 42):
    """3D conformer with hydrogens from SMILES; returns (sdf_path, heavy_atoms) or None."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    heavy = mol.GetNumHeavyAtoms()
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3(); params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    fd, path = tempfile.mkstemp(suffix=".sdf", prefix="panel_lig_"); os.close(fd)
    w = Chem.SDWriter(path); w.write(mol); w.close()
    return path, heavy


class PanelDocker(GninaDocking):
    """GNINA docking of a SMILES into a registry pocket (key 'rx_<gene>')."""

    def dock_smiles(self, name: str, smiles: str, receptor_key: str, exhaustiveness: Optional[int] = None, timeout: int = 600, ref_mol=None) -> Optional[GninaResult]:
        """`ref_mol` (an RDKit molecule in the pocket's frame, e.g. the crystal ligand) adds pose RMSDs: res.pose_rmsd_top1 (best-scoring pose) and res.pose_rmsd_best (closest of all poses)."""
        if not self.use_gnina:
            return None
        files = pocket_files(receptor_key)
        if files is None:
            return None
        pocket_pdb, ref_pdb = files
        exh = int(exhaustiveness or self.gnina_exhaustiveness)
        key = (smiles, receptor_key, exh)
        with self._lock:
            hit = self._cache.get(key)
        if hit is not None:
            return hit
        meta = pocket_meta().get(receptor_key, {})
        base = dict(peptide=name, receptor=receptor_key, structure_source=f"{meta.get('method', '')}:{meta.get('pdb', '')}", structure_path=str(pocket_pdb))
        built = build_mol(smiles)
        if built is None:
            return GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False, failure_reason="ligand_build_failed")
        lig_path, heavy = built
        try:
            with tempfile.TemporaryDirectory() as tmp:
                out_sdf = os.path.join(tmp, "out.sdf")
                cmd = [self.gnina_path, "--receptor", str(pocket_pdb), "--ligand", lig_path, "--autobox_ligand", str(ref_pdb), "--autobox_add", str(AUTOBOX_ADD),
                       "--out", out_sdf, "--exhaustiveness", str(exh), "--num_modes", str(max(5, self.gnina_num_modes)), "--seed", "42", "--cpu", str(self.gnina_cpu_threads), "--cnn_scoring", "rescore"]
                cmd += ["--device", str(self.gnina_device)] if _has_gpu() else ["--no_gpu"]
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
                res = self._parse(proc, out_sdf, ref_pdb, heavy, base)
                res.pose_rmsd_top1 = res.pose_rmsd_best = None
                if ref_mol is not None and os.path.exists(out_sdf):
                    from rdkit import Chem
                    from rdkit.Chem import rdMolAlign
                    poses = [m for m in Chem.SDMolSupplier(out_sdf, removeHs=True) if m is not None and m.HasProp("minimizedAffinity")]
                    vals = []
                    for m in poses:
                        try:
                            vals.append((float(m.GetProp("minimizedAffinity")), rdMolAlign.CalcRMS(m, ref_mol)))
                        except Exception:
                            pass
                    if vals:
                        res.pose_rmsd_top1 = min(vals, key=lambda v: v[0])[1]
                        res.pose_rmsd_best = min(v[1] for v in vals)
        except subprocess.TimeoutExpired:
            res = GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False, failure_reason="timeout", heavy_atoms=heavy)
        finally:
            try:
                os.remove(lig_path)
            except OSError:
                pass
        with self._lock:
            self._cache[key] = res
        return res


_GPU: Optional[bool] = None


def _has_gpu() -> bool:
    global _GPU
    if _GPU is None:
        try:
            _GPU = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True, timeout=10).returncode == 0
        except Exception:
            _GPU = False
    return _GPU


def receptor_table() -> List[dict]:
    """Every registered target with its tier, structure, pocket origin and controls: the honest coverage table."""
    reg = json.loads((DATA / "registry.json").read_text())["targets"]
    tr = tiers(); pj = pocket_meta()
    out = []
    for t in reg:
        g = t["gene"]; r = tr.get(g, {})
        out.append({"gene": g, "name": t["name"], "modality": t["modality"], "mechanism": t["mechanism"], "uniprot": t["uniprot"]["accession"], "n_experimental_structures": t.get("n_experimental", 0),
                    "tier": r.get("tier"), "docking": bool(r.get("docking")), "structure": r.get("structure"), "pocket_ligand": r.get("ligand"), "note": r.get("note", ""),
                    "controls": t.get("controls", []), "has_pocket_files": pocket_files(f"rx_{g.lower()}") is not None})
    return out
