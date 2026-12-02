#!/usr/bin/env python
"""Write results/environment.txt: the Python and package versions and the git commit of the run, with no host name or user name.

    python scripts/write_environment.py
"""
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path

PKGS = ["numpy", "scipy", "pandas", "scikit-learn", "joblib", "torch", "rdkit", "fastapi", "uvicorn", "pydantic", "pydantic-settings", "jinja2", "matplotlib", "networkx",
        "fair-esm", "transformers", "biopython", "botorch", "gpytorch", "pytest"]


def version(p):
    try:
        return metadata.version(p) or "installed, version not reported"
    except metadata.PackageNotFoundError:
        return "not installed"


def sh(*cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception:
        return ""


def main():
    root = Path(__file__).resolve().parent.parent
    gpu = sh("nvidia-smi", "--query-gpu=name,driver_version", "--format=csv,noheader").splitlines()
    lines = ["# Environment of the last full run (no host or user names)", f"python {sys.version.split()[0]} on {platform.system()} {platform.release()} ({platform.machine()})",
             f"git commit {sh('git', '-C', str(root), 'rev-parse', '--short', 'HEAD')} on {sh('git', '-C', str(root), 'log', '-1', '--format=%cs')}",
             f"gpu: {gpu[0] if gpu else 'none detected'}", "", "packages:"]
    lines += [f"  {p}=={version(p)}" for p in PKGS]
    lines += ["", "external tools: " + ", ".join(f"{t}: {'found' if sh('which', t) else 'not found'}" for t in ("gnina", "chromium", "pdftotext"))]
    out = root / "results" / "environment.txt"
    out.write_text("\n".join(lines) + "\n")
    print(out)


if __name__ == "__main__":
    main()
