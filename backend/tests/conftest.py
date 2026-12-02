"""
SAVOUR — pytest configuration

Session-scoped fixture: initialises ML models once per test session.
This avoids re-training RandomForest models for every test function,
cutting full suite runtime from ~2.5 min to ~30 sec.
"""
import os
import sys
from pathlib import Path

# GNINA docking costs ~14 s per peptide-receptor pair and no test depends on it inside run_simulation;
# tests of the docking engine itself call it directly. Set SAVOURY_DOCKING=1 to run the full path.
os.environ.setdefault("SAVOURY_DOCKING", "0")
# the test suite makes many requests from one address: rate limits are tested in tests/test_security.py with their own settings
os.environ.setdefault("RATE_LIMIT_PER_MIN", "0")
os.environ.setdefault("RATE_LIMIT_HEAVY_PER_MIN", "0")

# Ensure backend/ is on sys.path for all tests
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest


@pytest.fixture(scope="session", autouse=True)
def trained_models():
    """
    Train and cache ML taste models once for the entire test session.
    All tests that call score_peptide() or run_simulation() will use
    the already-trained models without re-initialising.
    """
    from pipeline.savoury_twin_pipeline import ensure_models
    ensure_models()
    yield
    # No teardown needed — models are module-level singletons
