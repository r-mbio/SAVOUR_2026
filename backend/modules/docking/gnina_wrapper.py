"""
SAVOUR — GNINA docking wrapper (pocket-based)

Docks a flexible peptide into the REAL orthosteric pocket of each taste-receptor template:

* The search box is defined by the co-crystal ligand of the template structure (L-Trp in CaSR 5K5S, L-Gln in the
  T1R2a/T1R3 ligand-binding-domain template 5X2M, flufenamic acid in TAS2R14 8RQL, strychnine in TAS2R46 7XP6),
  prepared by scripts/prepare_docking_pockets.py. (An earlier version centred the box on the peptide's own,
  arbitrary coordinates, i.e. not on the receptor, and reported a constant placeholder affinity.)
* The reported numbers are GNINA's own: Vina-type ``minimizedAffinity`` (kcal/mol, more negative = better),
  CNN pose score (0-1, pose plausibility) and CNN affinity (pK units, higher = better), read from the output SDF.
* A pose only counts if its centroid lies inside the pocket (<= MAX_CENTROID_DIST from the reference ligand).
* Scores are size-dependent, so callers should compare them with the decoy distribution
  (modules.docking.calibration) rather than use raw values.
"""
from __future__ import annotations

import json
import logging
import math
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from threading import Lock
from typing import Dict, List, Optional, Tuple

from core.config import get_settings
from core.schemas import GpuBackendMode

logger = logging.getLogger(__name__)

POCKET_DIR = Path(__file__).resolve().parent.parent.parent / "data" / "receptors" / "pockets"
MAX_CENTROID_DIST = 9.0      # Å: a pose further than this from the reference ligand is outside the pocket
AUTOBOX_ADD = 6.0            # Å buffer around the reference ligand
DOCK_TIMEOUT_S = 240
DOCK_TIMEOUT_LONG_S = 1200
# sweet (T1R2/T1R3) and umami (T1R1/T1R3) both use the T1R2a/T1R3 ligand-binding-domain template 5X2M
POCKET_ALIAS = {"sweet_t1r2_t1r3": "t1r1_t1r3"}


@dataclass
class GninaResult:
    """Result of one peptide-pocket docking run."""
    peptide: str
    receptor: str
    affinity_score: float            # kcal/mol (GNINA minimizedAffinity of the best in-pocket pose); 0.0 if failed
    rmsd: float                      # centroid deviation (Å) of the best pose from the reference ligand
    num_poses: int
    success: bool
    structure_source: str = ""
    structure_path: str = ""
    log: str = ""
    cnn_score: float = 0.0           # CNN pose score (0-1)
    cnn_affinity: float = 0.0        # CNN affinity (pK units)
    heavy_atoms: int = 0
    ligand_efficiency: float = 0.0   # -affinity / heavy atoms (kcal/mol per heavy atom)
    poses_in_pocket: int = 0
    failure_reason: str = ""
    contacts: List[dict] = field(default_factory=list)   # pocket residues in contact with the best pose, with interaction type


def pocket_files(receptor: str) -> Optional[Tuple[Path, Path]]:
    pocket = POCKET_DIR / f"{receptor}_pocket.pdb"
    ref = POCKET_DIR / f"{receptor}_ref_ligand.pdb"
    return (pocket, ref) if pocket.exists() and ref.exists() else None


def pocket_meta() -> Dict[str, dict]:
    p = POCKET_DIR / "pockets.json"
    return json.loads(p.read_text()) if p.exists() else {}


def _ref_centroid(ref_pdb: Path) -> Tuple[float, float, float]:
    pts = []
    for line in ref_pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    n = max(1, len(pts))
    return tuple(sum(p[i] for p in pts) / n for i in range(3))  # type: ignore[return-value]


class GninaDocking:
    """Wrapper around the gnina executable. ``use_gnina`` is True only if a runnable binary exists."""

    # kept for backward compatibility (the pocket files are the source of truth)
    RECEPTOR_PDBS = {r: str(POCKET_DIR / f"{r}_pocket.pdb") for r in ("casr", "t1r1_t1r3", "sweet_t1r2_t1r3", "t2r")}

    def __init__(self, use_gnina: bool = True, verbose: bool = False,
                 gpu_backend_mode: Optional[GpuBackendMode | str] = None):
        self.verbose = verbose
        settings = get_settings()
        self.gnina_path = str(settings.gnina_executable or shutil.which("gnina") or "gnina")
        self.gnina_device = int(getattr(settings, "gnina_device", 0) or 0)
        self.gnina_exhaustiveness = int(getattr(settings, "gnina_exhaustiveness", 8) or 8)
        self.gnina_num_modes = max(3, int(getattr(settings, "gnina_num_modes", 3) or 3))
        self.gnina_cpu_threads = int(getattr(settings, "gnina_cpu_threads", 2) or 2)
        self.gpu_enabled = self._resolve_gpu_enabled(gpu_backend_mode)
        self.cuda_available = self._cuda_available()
        self.use_gnina = use_gnina and self._check_gnina()
        self._cache: Dict[tuple, GninaResult] = {}
        self._lock = Lock()
        self.scoring: Optional[str] = None      # None: GNINA's default empirical function (unchanged behaviour); or vina, vinardo, ad4_scoring, dkoes_scoring (sensitivity analyses only)
        if self.verbose:
            logger.info("gnina %s (%s)", "enabled" if self.use_gnina else "unavailable", self.gnina_path)

    # ── environment ────────────────────────────────────────────────────────────
    def _resolve_gpu_enabled(self, mode: Optional[GpuBackendMode | str]) -> bool:
        if mode is None:
            return bool(getattr(get_settings(), "gpu_gnina_enabled", True))
        m = mode.value if hasattr(mode, "value") else str(mode)
        return m in {"gnina", "both"}

    def _cuda_available(self) -> bool:
        try:
            import torch
            return bool(torch.cuda.is_available())
        except Exception:
            return False

    def _check_gnina(self) -> bool:
        try:
            r = subprocess.run([self.gnina_path, "--version"], capture_output=True, text=True, timeout=10)
            return r.returncode == 0
        except Exception:
            return False

    # ── ligand preparation ─────────────────────────────────────────────────────
    @staticmethod
    def _build_ligand(sequence: str) -> Optional[Tuple[str, int]]:
        """Build a protonated 3D peptide conformer with RDKit; returns (sdf_path, heavy_atom_count)."""
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
        except Exception:
            return None
        try:
            mol = Chem.MolFromSequence(sequence)
            if mol is None:
                return None
            heavy = mol.GetNumHeavyAtoms()
            mol = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 42
            if AllChem.EmbedMolecule(mol, params) != 0:
                params.useRandomCoords = True
                if AllChem.EmbedMolecule(mol, params) != 0:
                    return None
            try:
                AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
            except Exception:
                try:
                    AllChem.UFFOptimizeMolecule(mol, maxIters=500)
                except Exception:
                    pass
            fd, path = tempfile.mkstemp(suffix=".sdf", prefix="gnina_ligand_")
            os.close(fd)
            w = Chem.SDWriter(path)
            w.write(mol)
            w.close()
            return path, heavy
        except Exception:
            return None

    # ── docking ────────────────────────────────────────────────────────────────
    def dock_peptide(self, peptide: str, receptor: str, exhaustiveness: Optional[int] = None) -> Optional[GninaResult]:
        """Dock ``peptide`` into the pocket of ``receptor``. Returns None when docking is impossible in this
        environment (no gnina, no pocket files); returns a GninaResult(success=False, ...) when a run failed."""
        if not self.use_gnina:
            return None
        receptor = POCKET_ALIAS.get(receptor, receptor)      # receptors sharing one template share one docking
        files = pocket_files(receptor)
        if files is None:
            return None
        pocket_pdb, ref_pdb = files
        exh = int(exhaustiveness or self.gnina_exhaustiveness)
        key = (peptide, receptor, exh, self.gnina_num_modes, self.scoring)
        with self._lock:
            hit = self._cache.get(key)
        if hit is not None:
            return hit

        meta = pocket_meta().get(receptor, {})
        src = f"pdb_{meta.get('pdb', 'unknown')}_cocrystal_pocket"
        base = dict(peptide=peptide, receptor=receptor, structure_source=src, structure_path=str(pocket_pdb))

        built = self._build_ligand(peptide)
        if built is None:
            res = GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False,
                              failure_reason="ligand_build_failed", log="RDKit could not build a 3D peptide")
            with self._lock:
                self._cache[key] = res
            return res
        lig_path, heavy = built
        try:
            with tempfile.TemporaryDirectory() as tmp:
                out_sdf = os.path.join(tmp, "out.sdf")
                cmd = [self.gnina_path, "--receptor", str(pocket_pdb), "--ligand", lig_path,
                       "--autobox_ligand", str(ref_pdb), "--autobox_add", str(AUTOBOX_ADD),
                       "--out", out_sdf, "--exhaustiveness", str(exh), "--num_modes", str(self.gnina_num_modes),
                       "--seed", "42", "--cpu", str(self.gnina_cpu_threads), "--cnn_scoring", "rescore"]
                if self.scoring:
                    cmd += ["--scoring", self.scoring]
                if self.gpu_enabled and self.cuda_available:
                    cmd += ["--device", str(self.gnina_device)]
                else:
                    cmd.append("--no_gpu")
                limit = DOCK_TIMEOUT_S if len(peptide) <= 5 else DOCK_TIMEOUT_LONG_S    # 6-8-mers have many torsions
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=limit)
                res = self._parse(proc, out_sdf, ref_pdb, heavy, base)
        except subprocess.TimeoutExpired:
            res = GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False,
                              failure_reason="timeout", log=f"gnina timed out after {limit}s", heavy_atoms=heavy)
        except Exception as exc:
            res = GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False,
                              failure_reason="error", log=f"gnina error: {exc}", heavy_atoms=heavy)
        finally:
            try:
                os.remove(lig_path)
            except OSError:
                pass
        with self._lock:
            self._cache[key] = res
        return res

    def _parse(self, proc: subprocess.CompletedProcess, out_sdf: str, ref_pdb: Path, heavy: int, base: dict) -> GninaResult:
        if proc.returncode != 0 or not os.path.exists(out_sdf):
            return GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False, heavy_atoms=heavy,
                               failure_reason="gnina_failed", log=(proc.stderr or proc.stdout or "")[-500:])
        try:
            from rdkit import Chem
        except Exception as exc:
            return GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False, heavy_atoms=heavy,
                               failure_reason="rdkit_missing", log=str(exc))
        cx, cy, cz = _ref_centroid(ref_pdb)
        poses = []
        for mol in Chem.SDMolSupplier(out_sdf, removeHs=True):
            if mol is None or not mol.HasProp("minimizedAffinity"):
                continue
            pos = mol.GetConformer().GetPositions()
            mx, my, mz = pos.mean(axis=0)
            dist = math.dist((mx, my, mz), (cx, cy, cz))
            poses.append({
                "mol": mol,
                "aff": float(mol.GetProp("minimizedAffinity")),
                "cnn_score": float(mol.GetProp("CNNscore")) if mol.HasProp("CNNscore") else 0.0,
                "cnn_aff": float(mol.GetProp("CNNaffinity")) if mol.HasProp("CNNaffinity") else 0.0,
                "dist": dist,
            })
        in_pocket = [p for p in poses if p["dist"] <= MAX_CENTROID_DIST]
        if not poses:
            return GninaResult(**base, affinity_score=0.0, rmsd=0.0, num_poses=0, success=False, heavy_atoms=heavy,
                               failure_reason="no_poses", log="gnina produced no poses")
        if not in_pocket:
            return GninaResult(**base, affinity_score=0.0, rmsd=min(p["dist"] for p in poses), num_poses=len(poses),
                               success=False, heavy_atoms=heavy, failure_reason="no_pose_in_pocket",
                               log=f"all {len(poses)} poses lie > {MAX_CENTROID_DIST} Å from the pocket")
        best = min(in_pocket, key=lambda p: p["aff"])
        try:
            contacts = interaction_contacts(best["mol"], ref_pdb.parent / ref_pdb.name.replace("_ref_ligand", "_pocket"))
        except Exception as exc:                       # contacts are descriptive; never fail a docking over them
            logger.debug("contact analysis failed: %s", exc)
            contacts = []
        return GninaResult(**base, affinity_score=best["aff"], rmsd=round(best["dist"], 2), num_poses=len(poses),
                           success=True, heavy_atoms=heavy, cnn_score=best["cnn_score"], cnn_affinity=best["cnn_aff"],
                           ligand_efficiency=round(-best["aff"] / max(1, heavy), 4), poses_in_pocket=len(in_pocket),
                           log=f"best of {len(in_pocket)} in-pocket poses", contacts=contacts)


_POCKET_ATOMS: Dict[str, list] = {}
_HYDROPHOBIC_RES = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR", "CYS"}
_BASIC = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE"), ("HIS", "ND1"), ("HIS", "NE2")}
_ACIDIC = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}


def _pocket_atoms(pocket_pdb: Path) -> list:
    key = str(pocket_pdb)
    if key not in _POCKET_ATOMS:
        atoms = []
        for line in pocket_pdb.read_text().splitlines():
            if line.startswith("ATOM"):
                atoms.append((line[21], line[22:26].strip(), line[17:20].strip(), line[12:16].strip(),
                              line[76:78].strip() or line[12:16].strip()[0],
                              (float(line[30:38]), float(line[38:46]), float(line[46:54]))))
        _POCKET_ATOMS[key] = atoms
    return _POCKET_ATOMS[key]


def interaction_contacts(mol, pocket_pdb: Path, cutoff: float = 4.0) -> List[dict]:
    """Residues of the pocket in contact with a docked pose and the strongest interaction type per residue:
    salt_bridge (≤ 4.0 Å between a ligand carboxylate O / amine N and an oppositely charged side chain),
    hbond (N/O…N/O ≤ 3.5 Å), hydrophobic (ligand C … apolar side-chain C ≤ 4.0 Å), else contact (any heavy atoms ≤ 4.0 Å)."""
    import numpy as np
    from rdkit import Chem
    pos = mol.GetConformer().GetPositions()
    carbox = {a for m in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX1,OX2H1]")) for a in m[1:]}
    amines = {m[0] for m in mol.GetSubstructMatches(Chem.MolFromSmarts("[NX3;H2,H3;!$(N-C=O)]"))}
    lig = [(i, a.GetSymbol(), pos[i]) for i, a in enumerate(mol.GetAtoms())]
    rank = {"contact": 0, "hydrophobic": 1, "hbond": 2, "salt_bridge": 3}
    res: Dict[tuple, dict] = {}
    for chain, resi, resn, aname, el, xyz in _pocket_atoms(pocket_pdb):
        d_all = [(np.linalg.norm(p - np.array(xyz)), i, sym) for i, sym, p in lig]
        dmin, imin, symmin = min(d_all, key=lambda t: t[0])
        if dmin > cutoff:
            continue
        kind = "contact"
        for d, i, sym in d_all:
            if d > cutoff:
                continue
            if (resn, aname) in _BASIC and i in carbox and d <= 4.0 or (resn, aname) in _ACIDIC and i in amines and d <= 4.0:
                t = "salt_bridge"
            elif sym in "NO" and el in ("N", "O") and d <= 3.5:
                t = "hbond"
            elif sym == "C" and el == "C" and resn in _HYDROPHOBIC_RES and not aname in ("C", "CA", "N", "O") and d <= 4.0:
                t = "hydrophobic"
            else:
                t = "contact"
            if rank[t] > rank[kind]:
                kind = t
        key = (chain, resi, resn)
        cur = res.get(key)
        if cur is None or rank[kind] > rank[cur["type"]]:
            res[key] = {"chain": chain, "resi": int(resi), "resn": resn, "type": kind, "dist": round(float(dmin), 2)}
        elif cur is not None and dmin < cur["dist"] and rank[kind] == rank[cur["type"]]:
            cur["dist"] = round(float(dmin), 2)
    return sorted(res.values(), key=lambda r: (r["chain"], r["resi"]))


def dock_with_gnina(peptide: str, receptor: str) -> Optional[GninaResult]:
    """Convenience wrapper."""
    return GninaDocking().dock_peptide(peptide, receptor)
