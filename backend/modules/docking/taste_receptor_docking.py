"""
SAVOUR — Molecular Docking Engine
Peptide-receptor docking for taste prediction refinement.

Receptors:
- CaSR (Calcium-Sensing Receptor): Kokumi taste
- T1R1/T1R3: Umami taste
- T1R2/T1R3: Sweet taste
- T2R (Taste2Receptor): Bitter taste

Docking approach:
1. Pharmacophore scoring (rule-based)
2. Shape-based docking (RDKit - optional)
3. Iterative optimization loop

Note: Uses NumPy for numerical operations only.
"""
from __future__ import annotations
import numpy as np
from typing import Dict, List, Tuple, Optional
from dataclasses import dataclass
from threading import Lock
from rdkit import Chem
from core.constants import ACIDIC_AA, HYDROPHOBIC_AA, BASIC_AA, AROMATIC_AA
from core.schemas import GpuBackendMode
from modules.receptors.casr_pharmacophore import score_casr_pharmacophore
from modules.receptors.t1r1_t1r3_features import score_t1r1_t1r3
from modules.taste.sweet_scorer import score_sweet
from .gnina_wrapper import GninaDocking, GninaResult
from . import calibration


@dataclass
class DockingResult:
    """Result from peptide-receptor docking."""
    peptide: str
    receptor: str  # 'casr', 't1r1_t1r3', 'sweet_t1r2_t1r3', 't2r'
    binding_score: float  # Lower is better (kcal/mol)
    pharmacophore_score: float  # 0-1, higher is better
    shape_complementarity: float  # 0-1
    clash_penalty: float  # 0-1, lower is better
    final_score: float  # Combined score
    receptor_label: str = ""
    method: str = "heuristic"
    pose: Optional[Chem.Mol] = None
    gnina_affinity_score: Optional[float] = None
    confidence: float = 0.45
    details: Dict = None


# Weight of the pharmacophore score in final_score = w * pharmacophore + (1 - w) * structural. Set to 1.0 because the docking enrichment test
# (scripts/docking_enrichment.py, results/analysis/docking_enrichment.md) showed that the GNINA affinity and the decoy-calibrated structural
# score do NOT separate known taste-active from inactive peptides (AUC ~0.5, intervals include 0.5), while the pharmacophore score does; mixing
# the structural term in at 0.5 lowered the AUC (umami vs benchmark negatives 0.84 -> 0.78). The GNINA terms are still computed and reported
# for pose / contact inspection, but carry no weight in the score.
PHARMACOPHORE_WEIGHT = 1.0


class TasteReceptorDocking:
    """
    Docking engine for taste receptors.
    
    Receptor binding sites:
    - CaSR: Extracellular domain (ECD) with Gla domain
    - T1R1/T1R3: Venus flytrap domain (VFT)
    - T1R2/T1R3: Venus flytrap domain (VFT)
    - T2R: Transmembrane domain (TMD)
    """
    
    # Receptor binding site properties
    RECEPTOR_SITES = {
        'casr': {
            'name': 'CaSR Extracellular Domain',
            'volume': 500,  # Å³
            'hydrophobic_patches': ['L25', 'V30', 'M35'],
            'acidic_patches': ['D20', 'E25'],
            'basic_patches': ['K30', 'R35'],
            'aromatic_patches': ['F25', 'Y30'],
            'optimal_length': (2, 6),
            'key_features': ['acidic_n_term', 'hydrophobic_pos2', 'small_c_term']
        },
        't1r1_t1r3': {
            'name': 'T1R1/T1R3 Venus Flytrap Domain',
            'volume': 600,  # Å³
            'hydrophobic_patches': ['L50', 'V55', 'I60'],
            'acidic_patches': ['D45', 'E50'],
            'basic_patches': ['K55', 'R60'],
            'aromatic_patches': ['F50', 'Y55'],
            'optimal_length': (2, 8),
            'key_features': ['acidic_rich', 'short_length', 'terminal_acidic']
        },
        'sweet_t1r2_t1r3': {
            'name': 'T1R2/T1R3 Sweet Receptor',
            'volume': 620,  # Å³
            'hydrophobic_patches': ['L48', 'V53', 'I58'],
            'acidic_patches': ['D44', 'E49'],
            'basic_patches': ['K54', 'R59'],
            'aromatic_patches': ['F49', 'Y54'],
            'optimal_length': (2, 8),
            'key_features': ['balanced_polarity', 'short_length', 'low_bitter']
        },
        't2r': {
            'name': 'T2R Transmembrane Domain',
            'volume': 450,  # Å³
            'hydrophobic_patches': ['L75', 'V80', 'I85'],
            'acidic_patches': ['D70', 'E75'],
            'basic_patches': ['K80', 'R85'],
            'aromatic_patches': ['F75', 'Y80'],
            'optimal_length': (5, 15),
            'key_features': ['hydrophobic_rich', 'basic_c_term', 'long_length']
        }
    }
    
    def __init__(self, gpu_backend_mode: Optional[GpuBackendMode | str] = None):
        """Initialize docking engine."""
        try:
            self.gnina = GninaDocking(use_gnina=True, gpu_backend_mode=gpu_backend_mode)
        except Exception:
            self.gnina = None
        self.gpu_backend_mode = gpu_backend_mode
        self._dock_cache: Dict[Tuple[str, str], DockingResult] = {}
        self._dock_cache_lock = Lock()
    
    def dock_peptide(self, peptide: str, receptor: str) -> DockingResult:
        """Score one peptide against one taste receptor.

        final_score (0-1) = PHARMACOPHORE_WEIGHT * pharmacophore score + (1 - PHARMACOPHORE_WEIGHT) * structural score (weight 1.0: see the
        note above), where the structural score is the
        peptide's GNINA docking result into the receptor's real binding pocket, expressed as the share of
        length-matched random decoy peptides it beats (modules.docking.calibration). If GNINA, the pocket files or
        the calibration table are unavailable, final_score is the pharmacophore score alone and ``method`` says
        "heuristic". Nothing here is invented: no constant shape/clash terms, and kcal/mol values are GNINA's.
        """
        if receptor not in self.RECEPTOR_SITES:
            raise ValueError(f"Unknown receptor: {receptor}. Use: {list(self.RECEPTOR_SITES.keys())}")

        peptide = peptide.upper()
        cache_key = (peptide, receptor)
        with self._dock_cache_lock:
            cached = self._dock_cache.get(cache_key)
        if cached is not None:
            return cached

        site = self.RECEPTOR_SITES[receptor]
        receptor_explanation = ""
        if receptor == "casr":
            pharmacophore, receptor_explanation = score_casr_pharmacophore(peptide)
        elif receptor == "t1r1_t1r3":
            pharmacophore, receptor_explanation = score_t1r1_t1r3(peptide)
        elif receptor == "sweet_t1r2_t1r3":
            sw = score_sweet(peptide)
            pharmacophore, receptor_explanation = sw["sweet_score"], sw["explanation"]
        else:
            pharmacophore = self._calculate_pharmacophore_score(peptide, receptor)
            receptor_explanation = self._t2r_explanation(peptide)
        pharmacophore = float(max(0.0, min(1.0, pharmacophore)))

        gres = None
        if self.gnina and self.gnina.use_gnina:
            gres = self.gnina.dock_peptide(peptide, receptor)
        structural = None
        if gres is not None and gres.success:
            structural = calibration.structural_score(receptor, len(peptide), gres.affinity_score, gres.cnn_affinity)

        if structural is not None:
            final_score = PHARMACOPHORE_WEIGHT * pharmacophore + (1.0 - PHARMACOPHORE_WEIGHT) * structural["score"]
            method = "gnina+heuristic"
            confidence = 0.6 if gres.cnn_score >= 0.5 else 0.5
        else:
            final_score = pharmacophore
            method = "heuristic"
            confidence = 0.4

        details = {
            "peptide_length": len(peptide),
            "hydrophobic_fraction": self._hydrophobic_fraction(peptide),
            "acidic_fraction": self._acidic_fraction(peptide),
            "basic_fraction": self._basic_fraction(peptide),
            "aromatic_fraction": self._aromatic_fraction(peptide),
            "receptor_site": site["name"],
            "optimal_length": site["optimal_length"],
            "receptor_explanation": receptor_explanation,
            "gnina_used": bool(gres is not None and gres.success),
            "structural_score": None if structural is None else structural["score"],
            "structure_note": self._structure_note(receptor),
        }
        from modules.docking.pocket_support import support_from_gnina
        details["pocket_support"] = support_from_gnina(receptor, peptide, gres)
        if gres is not None:
            details.update({
                "gnina_log": gres.log, "gnina_num_poses": gres.num_poses, "gnina_poses_in_pocket": gres.poses_in_pocket,
                "structure_source": gres.structure_source, "structure_path": gres.structure_path,
                "gnina_failure": gres.failure_reason, "gnina_cnn_pose_score": gres.cnn_score,
                "gnina_cnn_affinity": gres.cnn_affinity, "gnina_ligand_efficiency": gres.ligand_efficiency,
                "pose_centroid_dev_A": gres.rmsd, "gnina_contacts": gres.contacts,
            })
            if structural is not None:
                details["decoy_percentile_affinity"] = structural["pct_affinity"]
                details["decoy_percentile_cnn"] = structural["pct_cnn"]
                details["n_decoys"] = structural["n_decoys"]

        result_obj = DockingResult(
            peptide=peptide, receptor=receptor,
            binding_score=round(gres.affinity_score, 3) if gres is not None and gres.success else 0.0,   # GNINA kcal/mol
            pharmacophore_score=round(pharmacophore, 3),
            shape_complementarity=round(gres.cnn_score, 3) if gres is not None and gres.success else 0.0,  # CNN pose score
            clash_penalty=0.0,
            final_score=round(final_score, 3),
            receptor_label=site["name"], method=method, pose=None,
            gnina_affinity_score=gres.affinity_score if gres is not None and gres.success else None,
            confidence=confidence, details=details,
        )
        with self._dock_cache_lock:
            self._dock_cache[cache_key] = result_obj
        return result_obj

    @staticmethod
    def _structure_note(receptor: str) -> str:
        notes = {
            "casr": "Human CaSR extracellular domain (PDB 5K5S), Venus-flytrap amino-acid site (co-crystal L-Trp).",
            "t1r1_t1r3": "Medaka T1R2a/T1R3 ligand-binding-domain homolog (PDB 5X2M, co-crystal L-Gln); NOT the human "
                         "T1R1/T1R3 heterodimer, so umami docking is a homology-level proxy.",
            "sweet_t1r2_t1r3": "Medaka T1R2a/T1R3 ligand-binding domains (PDB 5X2M, co-crystal L-Gln).",
            "t2r": "Human TAS2R14 (PDB 8RQL, co-crystal flufenamic acid): ONE of 25 human bitter receptors, "
                   "so this is a single-receptor bitter proxy.",
        }
        return notes.get(receptor, "")

    def dock_batch(self, peptides: List[str], receptor: str) -> List[DockingResult]:
        """Dock multiple peptides to a receptor."""
        return [self.dock_peptide(p, receptor) for p in peptides]
    
    def dock_all_receptors(self, peptide: str) -> Dict[str, DockingResult]:
        """Dock a peptide to all taste receptors."""
        results = {}
        for receptor in self.RECEPTOR_SITES.keys():
            results[receptor] = self.dock_peptide(peptide, receptor)
        return results
    
    def _t2r_explanation(self, peptide: str) -> str:
        """Explain the heuristic bitter-receptor signal."""
        hydrophobic_frac = self._hydrophobic_fraction(peptide)
        basic_frac = self._basic_fraction(peptide)
        aromatic_frac = self._aromatic_fraction(peptide)
        return (
            f"T2R heuristic: hydrophobic={hydrophobic_frac:.2f}, "
            f"basic={basic_frac:.2f}, aromatic={aromatic_frac:.2f}"
        )
    
    def _calculate_pharmacophore_score(self, peptide: str, receptor: str) -> float:
        """Calculate pharmacophore compatibility score."""
        score = 0.0
        site = self.RECEPTOR_SITES[receptor]
        
        # Length compatibility
        length = len(peptide)
        opt_len = site['optimal_length']
        if opt_len[0] <= length <= opt_len[1]:
            score += 0.3
        elif abs(length - opt_len[0]) <= 2 or abs(length - opt_len[1]) <= 2:
            score += 0.15
        
        # Hydrophobic compatibility
        hydrophobic_frac = self._hydrophobic_fraction(peptide)
        if receptor == 't2r':  # Bitter receptors like hydrophobic
            score += 0.3 * hydrophobic_frac
        elif receptor in ['casr', 't1r1_t1r3']:  # Kokumi/umami prefer moderate
            score += 0.2 * max(0, 1 - abs(hydrophobic_frac - 0.4))
        elif receptor == 'sweet_t1r2_t1r3':
            score += 0.25 * max(0, 1 - abs(hydrophobic_frac - 0.35))
        
        # Acidic compatibility
        acidic_frac = self._acidic_fraction(peptide)
        if receptor in ['casr', 't1r1_t1r3']:  # Kokumi/umami like acidic
            score += 0.3 * acidic_frac
        elif receptor == 'sweet_t1r2_t1r3':
            score += 0.15 * max(0, 1 - abs(acidic_frac - 0.15))
        
        # Basic compatibility
        basic_frac = self._basic_fraction(peptide)
        if receptor == 't2r':  # Bitter receptors like basic
            score += 0.2 * basic_frac
        elif receptor == 'sweet_t1r2_t1r3':
            score += 0.10 * max(0, 1 - basic_frac)
        
        # Aromatic compatibility
        aromatic_frac = self._aromatic_fraction(peptide)
        if receptor == 'sweet_t1r2_t1r3':
            score += 0.05 * max(0, 1 - aromatic_frac)
        else:
            score += 0.1 * aromatic_frac
        
        return min(1.0, max(0.0, score))
    
    def _hydrophobic_fraction(self, sequence: str) -> float:
        """Calculate hydrophobic amino acid fraction."""
        if not sequence:
            return 0.0
        return sum(1 for aa in sequence.upper() if aa in HYDROPHOBIC_AA) / len(sequence)
    
    def _acidic_fraction(self, sequence: str) -> float:
        """Calculate acidic amino acid fraction."""
        if not sequence:
            return 0.0
        return sum(1 for aa in sequence.upper() if aa in ACIDIC_AA) / len(sequence)
    
    def _basic_fraction(self, sequence: str) -> float:
        """Calculate basic amino acid fraction."""
        if not sequence:
            return 0.0
        return sum(1 for aa in sequence.upper() if aa in BASIC_AA) / len(sequence)
    
    def _aromatic_fraction(self, sequence: str) -> float:
        """Calculate aromatic amino acid fraction."""
        if not sequence:
            return 0.0
        return sum(1 for aa in sequence.upper() if aa in AROMATIC_AA) / len(sequence)
    

# Convenience functions
_ENGINE: Optional[TasteReceptorDocking] = None
_ENGINE_BY_MODE: Dict[str, TasteReceptorDocking] = {}


def _get_engine(gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> TasteReceptorDocking:
    global _ENGINE
    if gpu_backend_mode is not None:
        mode_key = gpu_backend_mode.value if hasattr(gpu_backend_mode, "value") else str(gpu_backend_mode)
        engine = _ENGINE_BY_MODE.get(mode_key)
        if engine is None:
            engine = TasteReceptorDocking(gpu_backend_mode=gpu_backend_mode)
            _ENGINE_BY_MODE[mode_key] = engine
        return engine
    if _ENGINE is None:
        _ENGINE = TasteReceptorDocking()
    return _ENGINE


def dock_for_kokumi(peptide: str, gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> DockingResult:
    """Dock peptide to CaSR for kokumi prediction."""
    return _get_engine(gpu_backend_mode=gpu_backend_mode).dock_peptide(peptide, 'casr')


def dock_for_umami(peptide: str, gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> DockingResult:
    """Dock peptide to T1R1/T1R3 for umami prediction."""
    return _get_engine(gpu_backend_mode=gpu_backend_mode).dock_peptide(peptide, 't1r1_t1r3')


def dock_for_sweet(peptide: str, gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> DockingResult:
    """Dock peptide to T1R2/T1R3 for sweet prediction."""
    return _get_engine(gpu_backend_mode=gpu_backend_mode).dock_peptide(peptide, 'sweet_t1r2_t1r3')


def dock_for_bitter(peptide: str, gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> DockingResult:
    """Dock peptide to T2R for bitter prediction."""
    return _get_engine(gpu_backend_mode=gpu_backend_mode).dock_peptide(peptide, 't2r')


def dock_all_tastes(peptide: str, gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> Dict[str, DockingResult]:
    """Dock peptide to all taste receptors."""
    return _get_engine(gpu_backend_mode=gpu_backend_mode).dock_all_receptors(peptide)
