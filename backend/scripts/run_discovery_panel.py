#!/usr/bin/env python
"""Run the discovery pipeline over many real proteins and flavour targets; build a report per run and a summary.

  python scripts/run_discovery_panel.py --out results/panel [--dock-top 0] [--no-pdf]
"""
import argparse
import csv
import json
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from core.discovery_schemas import DiscoveryConstraints, DiscoveryRequest  # noqa: E402
from core.schemas import FoodSource  # noqa: E402
from modules.discovery import discover_peptides  # noqa: E402
from modules.reporting.discovery_report import build_discovery_report  # noqa: E402

# (fasta stem, source_type, [targets])
PANEL = [
    ("soy_storage", "soy", ["umami", "kokumi", "umami_kokumi", "meaty", "brothy"]),
    ("pea_storage", "pea", ["umami_kokumi", "mouthfulness", "umami", "kokumi", "meaty", "brothy"]),
    ("pea", "pea", ["umami_kokumi", "umami", "kokumi"]),
    ("wheat_gluten", "wheat_gluten", ["umami", "kokumi"]),
    ("milk", "milk", ["kokumi", "umami_kokumi"]),
    ("bovine_muscle", "meat", ["meaty", "brothy", "umami_kokumi"]),
    ("salmon", "fish", ["umami", "brothy"]),
    ("mushroom", "mushroom", ["umami", "meaty"]),
    ("rice", "custom", ["umami_kokumi"]),
    ("soy", "soy", ["umami_kokumi", "umami", "kokumi"]),
    ("wheat", "wheat_gluten", ["kokumi"]),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/panel")
    ap.add_argument("--dock-top", type=int, default=0)
    ap.add_argument("--no-pdf", action="store_true")
    ap.add_argument("--only", help="comma-separated fasta stems to run")
    ap.add_argument("--skip-existing", action="store_true", help="do not re-run a combination whose discovery_report.json already exists")
    ap.add_argument("--resume-after", help="marker file: runs whose discovery_report.json is newer than it are kept, not re-run (resume after an interruption)")
    a = ap.parse_args()
    root = Path(__file__).resolve().parent.parent
    out = root / a.out
    out.mkdir(parents=True, exist_ok=True)
    only = set(a.only.split(",")) if a.only else None
    rows = []
    for stem, stype, targets in PANEL:
        if only and stem not in only:
            continue
        f = root / "data" / "proteins" / f"{stem}.fasta"
        if not f.exists():
            print("missing", f)
            continue
        for tgt in targets:
            t0 = time.time()
            name = f"{stem}__{tgt}"
            if a.skip_existing and (out / name / "discovery_report.json").exists():
                print(f"{name}: exists, skipped", flush=True)
                continue
            try:
                req = DiscoveryRequest(
                    source=FoodSource(id=name, name=stem, source_type=stype, fasta_sequences=[f.read_text()]),
                    target=tgt, top_n=25, run_docking_top=a.dock_top,
                    constraints=DiscoveryConstraints())
                jf = out / name / "discovery_report.json"
                if a.resume_after and jf.exists() and jf.stat().st_mtime > Path(a.resume_after).stat().st_mtime:
                    from core.discovery_schemas import DiscoveryResult
                    res = DiscoveryResult(**json.loads(jf.read_text()))
                    paths = {"pdf": (out / name / "discovery_report.pdf").exists()}
                    print(f"{name}: kept (already re-run)", flush=True)
                else:
                    res = discover_peptides(req)
                    paths = build_discovery_report(res, out / name, basename="discovery_report", make_pdf=not a.no_pdf)
                top = res.peptides[0] if res.peptides else None
                proc = res.processes[0] if res.processes else None
                rows.append({
                    "protein_set": stem, "target": tgt, "proteins": res.n_proteins, "residues": res.n_residues,
                    "candidates": res.n_candidates, "passing": res.n_passing,
                    "top_peptide": top.sequence if top else "", "top_target": round(top.target_score, 3) if top else "",
                    "top_percentile": top.background_percentile if top else "", "top_bitter": round(top.bitter_score, 3) if top else "",
                    "top_route": top.route if top else "",
                    "best_process": " > ".join(proc.enzymes) if proc else "",
                    "process_released": proc.metrics.n_targets_released if proc else "",
                    "process_pool_bitter": proc.metrics.pool_bitter if proc else "",
                    "heat_step": (f"{proc.condition.heat_temperature_c:.0f}C x {proc.condition.heat_time_min:.0f}min "
                                  f"{proc.condition.sugar_type.value}") if proc and proc.condition.heat_temperature_c else "",
                    "verified_grade": (proc.verified_summary or {}).get("safety_grade", "") if proc else "",
                    "warnings": len(res.scoring_warnings), "pdf": bool(paths.get("pdf")),
                    "seconds": round(time.time() - t0, 1), "error": ""})
                print(f"{name}: {res.n_passing} passed, top {top.sequence if top else '-'}, "
                      f"{rows[-1]['seconds']}s", flush=True)
            except Exception as exc:
                traceback.print_exc()
                rows.append({"protein_set": stem, "target": tgt, "error": f"{type(exc).__name__}: {exc}",
                             "seconds": round(time.time() - t0, 1)})
    if rows:
        keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0].keys()).index(k) if k in rows[0] else 99)
        with open(out / "summary.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        (out / "summary.json").write_text(json.dumps(rows, indent=2))
    print(f"{len([r for r in rows if not r.get('error')])}/{len(rows)} runs succeeded -> {out}/summary.csv")


if __name__ == "__main__":
    main()
