#!/usr/bin/env python
"""Find taste-active peptides in protein FASTA file(s) and recommend a process.

  python scripts/discover_peptides.py proteins.fasta --target meaty --out results/discovery
  python scripts/discover_peptides.py soy.fasta --weights umami=0.6,kokumi=0.4 --max-bitter 0.2
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from core.discovery_schemas import DiscoveryConstraints, DiscoveryRequest  # noqa: E402
from core.schemas import FoodSource  # noqa: E402
from modules.discovery import discover_peptides  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta", nargs="+", help="FASTA file(s) with the protein(s)")
    ap.add_argument("--target", default="umami_kokumi", help="preset: umami, kokumi, umami_kokumi, meaty, brothy, mouthfulness, sweet")
    ap.add_argument("--weights", help="custom weights, e.g. umami=0.5,kokumi=0.3,meaty=0.2")
    ap.add_argument("--source-type", default="custom")
    ap.add_argument("--min-len", type=int, default=2)
    ap.add_argument("--max-len", type=int, default=8)
    ap.add_argument("--max-bitter", type=float, default=0.35)
    ap.add_argument("--allow-unreleasable", action="store_true", help="also list peptides no enzyme/cascade can release (synthesis only)")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--enzymes", help="comma-separated endoproteases (default: all food-grade)")
    ap.add_argument("--report", action="store_true", help="also write the journal-style HTML/PDF report")
    ap.add_argument("--dock-top", type=int, default=0, help="dock the top-N peptides into the receptor pockets (slow)")
    ap.add_argument("--allow-research-grade", action="store_true", help="allow tier-3 (research-grade / expensive) enzymes such as aminopeptidase N and carboxypeptidases")
    ap.add_argument("--cost-weight", type=float, default=0.5, help="weight of the enzyme-cost charge in the process objective (0 = ignore cost)")
    ap.add_argument("--no-process", action="store_true", help="skip the process/enzyme search")
    ap.add_argument("--out", default="results/discovery", help="output directory")
    a = ap.parse_args()

    weights = None
    if a.weights:
        weights = {k.strip(): float(v) for k, v in (kv.split("=") for kv in a.weights.split(","))}
    fasta = [Path(f).read_text() for f in a.fasta]
    req = DiscoveryRequest(
        source=FoodSource(id="cli", name=Path(a.fasta[0]).stem, source_type=a.source_type, fasta_sequences=fasta),
        target=a.target, taste_weights=weights, top_n=a.top, run_docking_top=a.dock_top, recommend_process=not a.no_process,
        allow_research_grade_enzymes=a.allow_research_grade, enzyme_cost_weight=a.cost_weight,
        enzymes=a.enzymes.split(",") if a.enzymes else None,
        constraints=DiscoveryConstraints(min_length=a.min_len, max_length=a.max_len, max_bitter=a.max_bitter,
                                         require_releasable=not a.allow_unreleasable),
    )
    res = discover_peptides(req)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    stem = f"{Path(a.fasta[0]).stem}_{res.target}"
    (out / f"{stem}.json").write_text(res.model_dump_json(indent=2))
    (out / f"{stem}.csv").write_text(res.csv)
    (out / f"{stem}.md").write_text(res.report_markdown)
    if a.report:
        from modules.reporting.discovery_report import build_discovery_report
        paths = build_discovery_report(res, out / "report", basename=stem)
        print("report:", paths["html"], paths["pdf"] or f"(no PDF: {paths['pdf_note']})")
    print(res.report_markdown)
    print(f"\nWrote {out}/{stem}.(json|csv|md)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
