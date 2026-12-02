"""
SAVOUR — Structural Biology Helpers

Utilities for resolving AlphaFold/ColabFold receptor structures used by docking.
"""
from .alphafold import (
    AlphaFoldStructureProvider,
    StructureArtifact,
    get_structure_provider,
)

__all__ = [
    "AlphaFoldStructureProvider",
    "StructureArtifact",
    "get_structure_provider",
]
