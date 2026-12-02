"""
SAVOUR — AlphaFold / ColabFold structure resolution

Provides a lightweight structural layer for receptor docking:
- use cached AlphaFold-generated PDBs when present
- optionally run an external AlphaFold/ColabFold command if configured

This module does not hard-require AlphaFold to be installed. It is a
best-effort structure source resolver for the GNINA docking path.
"""
from __future__ import annotations

import json
import os
import shlex
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from core.config import get_settings
from core.schemas import GpuBackendMode


@dataclass
class StructureArtifact:
    receptor: str
    path: Path
    source: str  # e.g. "alphafold_cache", "alphafold_generated", "user_supplied"
    confidence: float = 0.75
    note: str = ""


class AlphaFoldStructureProvider:
    """
    Resolve receptor structures from cache or optional AlphaFold execution.

    The provider looks for receptor PDBs in a configurable cache directory first.
    If no cached structure exists, it can optionally call an external command
    when a receptor sequence is available.
    """

    _CANDIDATE_FILENAMES: Dict[str, List[str]] = {
        "casr": ["casr_af2.pdb", "casr_alphafold.pdb", "casr_binding_site.pdb", "casr.pdb"],
        "t1r1_t1r3": [
            "t1r1_t1r3_af2.pdb",
            "t1r1_t1r3_alphafold.pdb",
            "t1r1_t1r3_binding_site.pdb",
            "t1r1_t1r3.pdb",
        ],
        "sweet_t1r2_t1r3": [
            "sweet_t1r2_t1r3_af2.pdb",
            "sweet_t1r2_t1r3_alphafold.pdb",
            "sweet_t1r2_t1r3_binding_site.pdb",
            "sweet_t1r2_t1r3.pdb",
            "t1r1_t1r3_binding_site.pdb",
        ],
        "t2r": ["t2r_af2.pdb", "t2r_alphafold.pdb", "t2r_binding_site.pdb", "t2r.pdb"],
    }
    _RECEPTOR_LABELS: Dict[str, str] = {
        "casr": "CaSR",
        "t1r1_t1r3": "T1R1/T1R3",
        "sweet_t1r2_t1r3": "T1R2/T1R3",
        "t2r": "T2R",
    }

    def __init__(self, gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> None:
        self.settings = get_settings()
        self.cache_dir = self.settings.alphafold_structure_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.manifest = self._load_manifest()
        self.cuda_device = int(getattr(self.settings, "alphafold_device", 0) or 0)
        self.gpu_enabled = self._resolve_gpu_enabled(gpu_backend_mode)

    def _resolve_gpu_enabled(self, gpu_backend_mode: Optional[GpuBackendMode | str]) -> bool:
        if gpu_backend_mode is None:
            return bool(getattr(self.settings, "gpu_alphafold_enabled", True))
        mode = gpu_backend_mode.value if hasattr(gpu_backend_mode, "value") else str(gpu_backend_mode)
        return mode in {"alphafold", "both"}

    def _manifest_paths(self) -> List[Path]:
        paths: List[Path] = []
        if self.settings.alphafold_manifest_path is not None:
            paths.append(self.settings.alphafold_manifest_path)
        paths.append(self.cache_dir / "receptors.json")
        paths.append(Path(__file__).resolve().parents[2] / "data" / "structures" / "receptors.json")
        return paths

    def _load_manifest(self) -> Dict[str, Dict]:
        """Merge the manifests, highest priority last: an empty template entry (no path, no sequence) must never hide a populated entry from a lower-priority file.
        (The generated cache-folder template used to be read first and hid the real receptor manifest, so every receptor looked unavailable.)"""
        merged: Dict[str, Dict] = {}
        for path in reversed(self._manifest_paths()):
            if not path.exists():
                continue
            try:
                with open(path, "r", encoding="utf-8") as f:
                    data = json.load(f)
            except Exception:
                continue
            if not isinstance(data, dict):
                continue
            for key, entry in data.items():
                if not isinstance(entry, dict):
                    continue
                populated = bool(entry.get("structure_path") or entry.get("sequence") or entry.get("sequences"))
                if key in merged and not populated:
                    continue
                merged[key] = entry
        return merged

    def save_manifest(self) -> Path:
        """Persist the current receptor manifest to the cache directory."""
        manifest_path = self.cache_dir / "receptors.json"
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        with open(manifest_path, "w", encoding="utf-8") as f:
            json.dump(self.manifest, f, indent=2, sort_keys=True)
        return manifest_path

    def upsert_receptor_spec(
        self,
        receptor: str,
        *,
        sequence: Optional[str] = None,
        sequences: Optional[List[str]] = None,
        structure_path: Optional[str] = None,
        source: Optional[str] = None,
        confidence: Optional[float] = None,
        note: Optional[str] = None,
    ) -> Dict:
        """Update or create a receptor manifest entry."""
        entry = dict(self.manifest.get(receptor, {}))
        if sequence is not None:
            entry["sequence"] = sequence
        if sequences is not None:
            entry["sequences"] = sequences
        if structure_path is not None:
            entry["structure_path"] = structure_path
        if source is not None:
            entry["source"] = source
        if confidence is not None:
            entry["confidence"] = confidence
        if note is not None:
            entry["note"] = note
        self.manifest[receptor] = entry
        return entry

    def _candidate_paths(self, receptor: str) -> List[Path]:
        names = self._CANDIDATE_FILENAMES.get(receptor, [f"{receptor}.pdb"])
        paths: List[Path] = []
        for name in names:
            paths.append(self.cache_dir / name)
            paths.append(self.cache_dir / receptor / name)
            paths.append(Path(__file__).resolve().parents[2] / "data" / "receptors" / name)
            paths.append(Path(__file__).resolve().parents[2] / "data" / "receptors" / receptor / name)
        return paths

    def resolve_receptor_structure(self, receptor: str) -> Optional[StructureArtifact]:
        """
        Resolve a receptor PDB.

        Priority:
        1. configured/generated structure path in manifest
        2. optional AlphaFold/ColabFold execution if configured and sequence exists
        3. cached AlphaFold or legacy receptor-path candidates
        """
        manifest_entry = self.manifest.get(receptor, {})
        manifest_path = manifest_entry.get("structure_path")
        if manifest_path:
            path = Path(manifest_path).expanduser()
            if not path.is_absolute():
                path = Path(__file__).resolve().parents[2] / path   # relative paths are relative to the backend folder
            if path.exists():
                return StructureArtifact(
                    receptor=receptor,
                    path=path,
                    source=manifest_entry.get("source", "manifest"),
                    confidence=float(manifest_entry.get("confidence", 0.8)),
                    note=str(manifest_entry.get("note", "Loaded from manifest.")),
                )

        sequences = manifest_entry.get("sequences")
        sequence = manifest_entry.get("sequence")
        if self.settings.alphafold_enabled and (sequence or sequences):
            generated = self._run_external_prediction(receptor, sequence=sequence, sequences=sequences)
            if generated is not None:
                return generated

        for path in self._candidate_paths(receptor):
            if path.exists():
                return StructureArtifact(
                    receptor=receptor,
                    path=path,
                    source="alphafold_cache" if self.cache_dir in path.parents else "user_supplied",
                    confidence=0.9,
                    note="Loaded receptor structure from local cache.",
                )

        return None

    def _run_external_prediction(
        self,
        receptor: str,
        sequence: Optional[str] = None,
        sequences: Optional[List[str]] = None,
        *,
        command_override: Optional[str] = None,
        model_preset_override: Optional[str] = None,
    ) -> Optional[StructureArtifact]:
        """
        Best-effort hook for external AlphaFold/ColabFold execution.

        The exact command is intentionally configurable because deployment
        environments differ. The command template may use placeholders:
        {input_fasta}, {output_dir}, {job_name}, {sequence}, {sequences}, {model_preset}, {cuda_visible_devices}, {use_gpu}.
        """
        command_template = command_override or self.settings.alphafold_command
        if not command_template:
            return None

        binary = shlex.split(command_template)[0]
        if shutil.which(binary) is None and not Path(binary).exists():
            return None

        job_name = f"alphafold_{receptor}"
        with tempfile.TemporaryDirectory(prefix=f"{job_name}_") as tmpdir:
            work_dir = Path(tmpdir)
            input_fasta = work_dir / f"{job_name}.fasta"
            output_dir = work_dir / "out"
            output_dir.mkdir(parents=True, exist_ok=True)
            if sequences:
                fasta_text = "".join(f">{job_name}_{idx+1}\n{seq}\n" for idx, seq in enumerate(sequences))
            elif sequence:
                fasta_text = f">{job_name}\n{sequence}\n"
            else:
                return None
            input_fasta.write_text(fasta_text, encoding="utf-8")

            # No shell: split the (operator-configured) template into argv first, then
            # substitute placeholders per-token, so substituted values can never be
            # interpreted as shell syntax or extra arguments.
            fmt_values = dict(
                input_fasta=str(input_fasta),
                output_dir=str(output_dir),
                job_name=job_name,
                sequence=sequence or "",
                sequences=";".join(sequences or []),
                model_preset=model_preset_override or self.settings.alphafold_model_preset,
                cuda_visible_devices=str(self.cuda_device),
                use_gpu="1" if self.gpu_enabled else "0",
            )
            try:
                cmd = [tok.format(**fmt_values) for tok in shlex.split(command_template)]
            except (KeyError, IndexError, ValueError):
                return None
            try:
                env = os.environ.copy()
                if self.gpu_enabled:
                    env["CUDA_VISIBLE_DEVICES"] = str(self.cuda_device)
                    env.setdefault("TF_FORCE_GPU_ALLOW_GROWTH", "true")
                    env.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
                else:
                    env["CUDA_VISIBLE_DEVICES"] = ""
                result = subprocess.run(cmd, shell=False, capture_output=True, text=True, timeout=3600, env=env)
                if result.returncode != 0:
                    return None
            except Exception:
                return None

            pdb_candidates = list(output_dir.rglob("*.pdb"))
            if not pdb_candidates:
                return None

            best_pdb = sorted(pdb_candidates, key=lambda p: p.stat().st_mtime, reverse=True)[0]
            final_path = self.cache_dir / f"{job_name}.pdb"
            try:
                shutil.copy2(best_pdb, final_path)
            except Exception:
                final_path = best_pdb

            return StructureArtifact(
                receptor=receptor,
                path=final_path,
                source="alphafold_generated",
                confidence=0.8,
                note="Generated via configured AlphaFold/ColabFold command.",
            )

    def refresh_structures(
        self,
        receptors: Optional[List[str]] = None,
        *,
        force_generate: bool = False,
        command_override: Optional[str] = None,
        model_preset_override: Optional[str] = None,
        save_manifest: bool = True,
    ) -> List[StructureArtifact]:
        """Resolve or generate structures for a set of receptors."""
        receptor_list = receptors or list(self._RECEPTOR_LABELS.keys())
        resolved: List[StructureArtifact] = []
        for receptor in receptor_list:
            if not force_generate:
                artifact = self.resolve_receptor_structure(receptor)
                if artifact is not None:
                    resolved.append(artifact)
                    continue

            entry = self.manifest.get(receptor, {})
            sequence = entry.get("sequence")
            sequences = entry.get("sequences")
            artifact = None
            if sequence or sequences:
                artifact = self._run_external_prediction(
                    receptor,
                    sequence=sequence,
                    sequences=sequences,
                    command_override=command_override,
                    model_preset_override=model_preset_override,
                )
            if artifact is None:
                artifact = StructureArtifact(
                    receptor=receptor,
                    path=Path(""),
                    source="unavailable",
                    confidence=0.0,
                    note="No cached structure, manifest path, or AlphaFold command/sequence available.",
                )
            else:
                self.upsert_receptor_spec(
                    receptor,
                    structure_path=str(artifact.path),
                    source=artifact.source,
                    confidence=artifact.confidence,
                    note=artifact.note,
                )
            resolved.append(artifact)

        if save_manifest:
            self.save_manifest()
        return resolved

    def receptor_spec(self, receptor: str) -> Dict:
        """Return a receptor manifest entry with label metadata."""
        entry = dict(self.manifest.get(receptor, {}))
        entry.setdefault("source", "unavailable")
        entry.setdefault("confidence", 0.0)
        entry.setdefault("note", "")
        entry["receptor"] = receptor
        entry["receptor_label"] = self._RECEPTOR_LABELS.get(receptor, receptor)
        return entry


_PROVIDER: Optional[AlphaFoldStructureProvider] = None


def get_structure_provider(gpu_backend_mode: Optional[GpuBackendMode | str] = None) -> AlphaFoldStructureProvider:
    global _PROVIDER
    if gpu_backend_mode is not None:
        return AlphaFoldStructureProvider(gpu_backend_mode=gpu_backend_mode)
    if _PROVIDER is None:
        _PROVIDER = AlphaFoldStructureProvider()
    return _PROVIDER
