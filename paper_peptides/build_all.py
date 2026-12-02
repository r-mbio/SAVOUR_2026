#!/usr/bin/env python
"""Build every figure, table and the manuscript of the peptide paper from the result files, then the manifest.

    python paper_peptides/build_all.py
"""
import subprocess
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
for s in ("make_figures.py", "make_tables.py", "build_manuscript.py", "references/write_log.py", "make_manifest.py"):
    r = subprocess.run([sys.executable, str(here / s)], capture_output=True, text=True)
    print(s, "ok" if r.returncode == 0 else "FAILED\n" + r.stderr[-800:])
    if r.returncode:
        sys.exit(1)
