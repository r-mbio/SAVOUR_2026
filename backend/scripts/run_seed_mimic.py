#!/usr/bin/env python
"""Whole-seed simulation on the SEED CORE sets (data/proteins/seed_core, built by build_seed_core.py: proteins actually present in the seed, not a whole proteome), with storage proteins dominating as they do in the real seed.

Each seed is run twice: FLAT (every protein counts equally, how the panel treats a proteome) and SEED (storage-protein groups carry the stated share of the protein mass,
the remaining proteins share the rest equally; modules/discovery/process.protein_shares). Only the process simulation (what is released, how much, how bitter) uses the
weights; which peptides are scored and pass the filters does not depend on them.

The group shares are approximate literature-style values and ARE ASSUMPTIONS: replace them with the cultivar's or the supplier's analysis (header-substring -> mass share of the
whole group; the share is split equally over the proteins that match). Exploratory: not part of the pre-registered wave-1 panel.

  python scripts/run_seed_mimic.py [--out results/seed_core] [--target umami_kokumi] [--only soy,pea,wheat]
"""
import argparse
import csv
import json
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from core.discovery_schemas import DiscoveryConstraints, DiscoveryRequest  # noqa: E402
from core.schemas import FoodSource  # noqa: E402
from modules.discovery import discover_peptides  # noqa: E402
from modules.discovery.candidates import parse_proteins  # noqa: E402
from modules.reporting.discovery_report import build_discovery_report  # noqa: E402

# fasta stem -> (FoodSourceType, {header substring: group share of total protein mass})
SEEDS = {
    "soy": ("soy", {"|GLYG": 0.35, "|GLC": 0.30}),                                  # glycinin (11S), beta-conglycinin (7S)
    "pea": ("pea", {"|LEG": 0.30, "|VCL": 0.20, "|CVC": 0.15, "|ALB": 0.10}),       # legumin, vicilin, convicilin, albumins
    "wheat": ("wheat_gluten", {"|GD": 0.35, "|GLT": 0.30}),                         # gliadins, glutenins
    "rice": ("custom", {"|GLU": 0.60, "|PRO": 0.08, "|GL19": 0.05, "|GLB": 0.05}),  # glutelins, prolamins, 19 kDa and 63 kDa globulins
}


def per_protein_weights(fasta_text, groups):
    """Split each group's share equally over the proteins whose header contains the key (first matching key wins, as in protein_shares)."""
    names = [n for n, _ in parse_proteins([fasta_text])]
    members = {k: [] for k in groups}
    for n in names:
        for k in groups:
            if k.lower() in n.lower():
                members[k].append(n)
                break
    w = {}
    for k, m in members.items():
        for n in m:
            w[n] = groups[k] / len(m)
    return w, {k: len(m) for k, m in members.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/seed_core")
    ap.add_argument("--target", default="umami_kokumi")
    ap.add_argument("--only")
    a = ap.parse_args()
    out = ROOT / a.out
    out.mkdir(parents=True, exist_ok=True)
    only = set(a.only.split(",")) if a.only else None
    rows = []
    for stem, (stype, groups) in SEEDS.items():
        if only and stem not in only:
            continue
        text = (ROOT / "data" / "proteins" / "seed_core" / f"{stem}.fasta").read_text()
        w, counts = per_protein_weights(text, groups)
        for mode, weights in (("flat", {}), ("seed", w)):
            name = f"{stem}__{mode}__{a.target}"
            t0 = time.time()
            try:
                req = DiscoveryRequest(source=FoodSource(id=name, name=f"{stem} ({mode})", source_type=stype, fasta_sequences=[text], protein_weights=weights),
                                       target=a.target, top_n=25, run_docking_top=0, constraints=DiscoveryConstraints())
                res = discover_peptides(req)
                (out / name).mkdir(exist_ok=True)
                build_discovery_report(res, out / name, basename="discovery_report", make_pdf=False)
                top = res.peptides[0] if res.peptides else None
                proc = res.processes[0] if res.processes else None
                rows.append({"seed": stem, "mode": mode, "proteins": res.n_proteins, "group_members": json.dumps(counts) if mode == "seed" else "",
                             "passing": res.n_passing, "top_peptide": top.sequence if top else "",
                             "best_process": " + ".join(proc.enzymes) if proc else "", "process_released": proc.metrics.n_targets_released if proc else "",
                             "target_yield": round(proc.metrics.target_yield, 4) if proc else "", "pool_bitter": proc.metrics.pool_bitter if proc else "",
                             "verified_grade": (proc.verified_summary or {}).get("safety_grade", "") if proc else "",
                             "seconds": round(time.time() - t0, 1), "error": ""})
                print(f"{name}: {res.n_passing} passed, process {rows[-1]['best_process']}, released {rows[-1]['process_released']}, {rows[-1]['seconds']}s", flush=True)
            except Exception as exc:
                traceback.print_exc()
                rows.append({"seed": stem, "mode": mode, "error": f"{type(exc).__name__}: {exc}"})
    if rows:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(out / "summary.csv", "w", newline="") as fh:
            w_ = csv.DictWriter(fh, fieldnames=keys)
            w_.writeheader()
            w_.writerows(rows)
        (out / "summary.json").write_text(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
