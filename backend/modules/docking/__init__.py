"""
SAVOUR — Molecular Docking Module

Provides peptide-receptor docking for taste prediction refinement.
Uses gnina (deep learning docking) when available, with pharmacophore fallback.
"""
from .taste_receptor_docking import (
    TasteReceptorDocking,
    DockingResult,
    dock_for_kokumi,
    dock_for_umami,
    dock_for_sweet,
    dock_for_bitter,
    dock_all_tastes
)
from .optimization_loop import (
    DockingGuidedOptimizer,
    OptimizationState,
    OptimizationResult,
    optimize_for_taste
)
from .receptor_feedback import (
    build_docking_summary,
    refine_condition_from_docking,
)
from .gnina_wrapper import (
    GninaDocking,
    GninaResult,
    dock_with_gnina
)
from modules.structure.alphafold import (
    AlphaFoldStructureProvider,
    StructureArtifact,
    get_structure_provider,
)

__all__ = [
    'TasteReceptorDocking',
    'DockingResult',
    'dock_for_kokumi',
    'dock_for_umami',
    'dock_for_sweet',
    'dock_for_bitter',
    'dock_all_tastes',
    'DockingGuidedOptimizer',
    'OptimizationState',
    'OptimizationResult',
    'optimize_for_taste',
    'build_docking_summary',
    'refine_condition_from_docking',
    'GninaDocking',
    'GninaResult',
    'dock_with_gnina',
    'AlphaFoldStructureProvider',
    'StructureArtifact',
    'get_structure_provider',
]
