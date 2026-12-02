#!/usr/bin/env python
"""Full report (docking, PDF) for one seed-core run, e.g. the storage-weighted pea seed.

  python scripts/run_seed_report.py pea [--out results/seed_core_reports] [--dock-top 8] [--target umami_kokumi]

Uses the group shares in run_seed_mimic.SEEDS. Exploratory: separate from the frozen wave-1 hand-off.
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from core.discovery_schemas import DiscoveryConstraints, DiscoveryRequest  # noqa: E402
from core.schemas import FoodSource  # noqa: E402
from modules.discovery import discover_peptides  # noqa: E402
from modules.reporting.discovery_report import build_discovery_report  # noqa: E402
from scripts.run_seed_mimic import SEEDS, per_protein_weights  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("crop", choices=sorted(SEEDS))
    ap.add_argument("--out", default="results/seed_core_reports")
    ap.add_argument("--dock-top", type=int, default=8)
    ap.add_argument("--target", default="umami_kokumi")
    a = ap.parse_args()
    stype, groups = SEEDS[a.crop]
    text = (ROOT / "data/proteins/seed_core" / f"{a.crop}.fasta").read_text()
    w, _ = per_protein_weights(text, groups)
    name = f"{a.crop}_seed__{a.target}"
    res = discover_peptides(DiscoveryRequest(
        source=FoodSource(id=name, name=f"{a.crop} seed core (storage-weighted)", source_type=stype, fasta_sequences=[text], protein_weights=w),
        target=a.target, top_n=25, run_docking_top=a.dock_top, constraints=DiscoveryConstraints()))
    paths = build_discovery_report(res, ROOT / a.out / name, basename="discovery_report", make_pdf=True)
    p = res.processes[0]
    print(name, "passing", res.n_passing, "process", " + ".join(p.enzymes), "released", p.metrics.n_targets_released, paths)


if __name__ == "__main__":
    main()
