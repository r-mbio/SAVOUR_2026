#!/usr/bin/env python
"""Does the docking negative result depend on the scoring function?

The same peptides as the enrichment test (scripts/docking_enrichment.py: 40 actives and 40 length-matched inactives for each of four receptor/reference sets, peptides of 2-5 residues,
seeded) are docked into the same pockets with GNINA under four empirical scoring functions: its default, Vina, Vinardo and AutoDock4. For each, the AUC (95 % bootstrap interval) for
separating actives from inactives is reported for the binding-energy score (more negative = better), the ligand efficiency (energy per heavy atom) and the CNN affinity that GNINA
adds by rescoring; peptide length is the control. The training table has changed since the first enrichment run (label repair), so the peptide set here is the current one and the
default-scoring row is re-run on it, so that all four scoring functions are compared on identical peptides.

  python scripts/docking_scoring_sensitivity.py [--n 40] [--workers 6]
Writes results/analysis/docking_scoring_sensitivity.json and .md
"""
import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts.docking_enrichment import SETS, auc_ci, build_jobs  # noqa: E402

SCORINGS = [None, "vina", "vinardo", "ad4_scoring"]
NAMES = {None: "GNINA default", "vina": "Vina", "vinardo": "Vinardo", "ad4_scoring": "AutoDock4"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--gpu", default="off", help="GNINA GPU mode: off (CPU, as in the first enrichment run) or gnina (GPU)")
    a = ap.parse_args()
    from modules.docking.gnina_wrapper import GninaDocking
    jobs = build_jobs(a.n)
    uniq = sorted({(j[0], j[3]) for j in jobs})
    out = {"protocol": __doc__.strip(), "n_unique_docks": len(uniq), "scorings": {}}
    t0 = time.time()
    for sc in SCORINGS:
        g = GninaDocking(use_gnina=True, gpu_backend_mode=a.gpu)
        if not g.use_gnina:
            raise SystemExit("GNINA unavailable")
        g.scoring = sc

        def one(k):
            r = g.dock_peptide(k[1], k[0])
            if r is None or not r.success:
                return k, None
            return k, {"affinity": r.affinity_score, "le": r.ligand_efficiency, "cnn": r.cnn_affinity}
        with ThreadPoolExecutor(a.workers) as ex:
            res = dict(ex.map(one, uniq))
        ok = sum(v is not None for v in res.values())
        print(f"{NAMES[sc]}: {ok}/{len(uniq)} docked ({time.time() - t0:.0f}s)", flush=True)
        sets = {}
        for rec, taste, ref in SETS:
            sub = [j for j in jobs if j[0] == rec and j[1] == taste and j[2] == ref]
            y = [j[4] for j in sub]
            get = lambda j, f: (lambda r: np.nan if r is None else f(r))(res[(j[0], j[3])])
            comps = {"binding energy": [get(j, lambda r: -r["affinity"]) for j in sub], "ligand efficiency": [get(j, lambda r: r["le"]) for j in sub],
                     "CNN affinity": [get(j, lambda r: r["cnn"]) for j in sub], "length (control)": [len(j[3]) for j in sub]}
            sets[f"{rec}|{taste}|{ref}"] = {c: (lambda r: None if r is None else {"auc": r[0], "ci": r[1], "n": r[2]})(auc_ci(y, s)) for c, s in comps.items()}
        out["scorings"][NAMES[sc]] = {"docked": ok, "sets": sets}
    (BACKEND / "results" / "analysis" / "docking_scoring_sensitivity.json").write_text(json.dumps(out, indent=1))
    L = ["# Docking enrichment under four scoring functions", "", "AUC [95 % CI] for separating known actives from length-matched inactives (0.5 = no discrimination).", ""]
    for key in next(iter(out["scorings"].values()))["sets"]:
        L += [f"## {key}", "", "| scoring | binding energy | ligand efficiency | CNN affinity | length (control) |", "|---|---|---|---|---|"]
        for nm, v in out["scorings"].items():
            row = v["sets"][key]
            f = lambda c: "-" if row[c] is None else f"{row[c]['auc']:.2f} [{row[c]['ci'][0]:.2f}, {row[c]['ci'][1]:.2f}]"
            L.append(f"| {nm} | {f('binding energy')} | {f('ligand efficiency')} | {f('CNN affinity')} | {f('length (control)')} |")
        L.append("")
    (BACKEND / "results" / "analysis" / "docking_scoring_sensitivity.md").write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
