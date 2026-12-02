"""
SAVOUR — Application Configuration
Uses pydantic-settings for environment variable management.
"""

from functools import lru_cache
import os
from pathlib import Path
from typing import Optional

from pydantic_settings import BaseSettings, SettingsConfigDict

from core.schemas import GpuBackendMode


class Settings(BaseSettings):
    model_config = SettingsConfigDict(
        env_file=".env",
        env_file_encoding="utf-8",
        case_sensitive=False,
        extra="ignore",
    )

    # ── Application ──────────────────────────────────────────────────────────
    app_name: str = "SAVOUR"
    app_version: str = "0.1.0"
    debug: str | bool = False
    log_level: str = "INFO"

    @property
    def debug_enabled(self) -> bool:
        value = self.debug
        if isinstance(value, bool):
            return value
        text = str(value).strip().lower()
        return text in {"1", "true", "yes", "y", "on", "debug"}

    # ── Server ───────────────────────────────────────────────────────────────
    host: str = "0.0.0.0"
    port: int = 8000
    cors_origins: list[str] = ["http://localhost:3000", "http://127.0.0.1:3000"]
    # Access control (app/security.py): API_KEY unset = open API; limits are requests per client per minute, 0 = off
    api_key: Optional[str] = None
    rate_limit_per_min: int = 600
    rate_limit_heavy_per_min: int = 30

    # ── Data paths ───────────────────────────────────────────────────────────
    data_dir: Path = Path(__file__).parent.parent / "data" / "seed"

    # ── OpenAI / LLM agent ───────────────────────────────────────────────────
    openai_api_key: Optional[str] = None
    openai_model: str = "gpt-4o"
    openai_max_tokens: int = 1024
    openai_temperature: float = 0.3
    # If key is absent, agent falls back to deterministic template engine
    @property
    def llm_enabled(self) -> bool:
        return bool(self.openai_api_key)

    # ── Optional orchestration LLM (local Ollama) ────────────────────────────
    # Used only to translate natural language into a validated tool plan.
    orchestration_llm_enabled: bool = False
    ollama_base_url: Optional[str] = "http://localhost:11434"
    ollama_model: str = "llama3.1:8b"
    orchestration_llm_timeout_s: float = 20.0

    @property
    def orchestration_llm_ready(self) -> bool:
        return bool(
            self.orchestration_llm_enabled
            and self.ollama_base_url
            and self.ollama_model
        )

    # ── ML model paths ───────────────────────────────────────────────────────
    torch_taste_model_path: Optional[Path] = None
    sklearn_model_cache_dir: Path = Path("/tmp/savoury_twin_models")

    # ── Structural biology / AlphaFold ─────────────────────────────────────
    alphafold_enabled: bool = True
    alphafold_structure_dir: Path = Path(__file__).parent.parent / "data" / "structures" / "alphafold"
    alphafold_manifest_path: Optional[Path] = None
    alphafold_command: Optional[str] = None
    alphafold_model_preset: str = "monomer_ptm"
    alphafold_num_recycles: int = 3
    alphafold_device: int = 0
    gnina_executable: Optional[Path] = None
    gnina_device: int = 0
    gnina_exhaustiveness: int = 8
    gnina_num_modes: int = 5
    gnina_cpu_threads: int = max(1, min(2, (os.cpu_count() or 1)))
    gpu_backend_mode: GpuBackendMode = GpuBackendMode.BOTH

    @property
    def gpu_gnina_enabled(self) -> bool:
        return self.gpu_backend_mode in {GpuBackendMode.GNINA, GpuBackendMode.BOTH}

    @property
    def gpu_alphafold_enabled(self) -> bool:
        return self.gpu_backend_mode in {GpuBackendMode.ALPHAFOLD, GpuBackendMode.BOTH}

    # ── Optimisation ─────────────────────────────────────────────────────────
    grid_optimizer_max_runs: int = 500
    bayesian_optimizer_n_initial: int = 5
    bayesian_optimizer_n_iterations: int = 20
    doe_default_runs: int = 16

    # ── Hydrolysis engine ────────────────────────────────────────────────────
    max_missed_cleavages: int = 2
    min_peptide_length: int = 2
    max_peptide_length: int = 20
    max_peptides_per_simulation: int = 5000

    # ── Safety ───────────────────────────────────────────────────────────────
    acid_hydrolysis_enabled_by_default: bool = False
    safety_block_on_grade_f: bool = True


@lru_cache(maxsize=1)
def get_settings() -> Settings:
    return Settings()
