"""Does an experimental human sweet-receptor structure change the docking result?

Pocket: human T1R2/T1R3 VFT domains with sucralose bound (PDB 9UTC, 2025; scripts/prepare_human_sweet_pocket.py), receptor key
t1r2_t1r3_human. Tests (GNINA default scoring, 2-5 residue peptides, 40 actives and 40 length-matched random food-protein fragments):
  * sweet peptides vs random fragments  (the human sweet receptor is the receptor for sweet tastants)
  * umami peptides vs random fragments  (transferred: no experimental human T1R1/T1R3 exists; labelled as such)
plus a control: sucralose redocked into its own pocket (centroid deviation of the best pose).
Writes results/analysis/docking_human_sweet.json and .md. The production panel is not changed.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

B = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(B))
sys.path.insert(0, str(B / "scripts"))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from docking_enrichment import load_master, random_fragments, auc_ci  # noqa: E402
from modules.docking.gnina_wrapper import GninaDocking, POCKET_DIR  # noqa: E402

REC = "t1r2_t1r3_human"


def control(g):
    pocket, ref = POCKET_DIR / f"{REC}_pocket.pdb", POCKET_DIR / f"{REC}_ref_ligand.pdb"
    with tempfile.TemporaryDirectory() as t:
        out = os.path.join(t, "o.sdf")
        cmd = [g.gnina_path, "--receptor", str(pocket), "--ligand", str(ref), "--autobox_ligand", str(ref), "--autobox_add", "8",
               "--out", out, "--exhaustiveness", "8", "--num_modes", "5", "--seed", "42", "--cnn_scoring", "rescore", "--device", "0"]
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if p.returncode != 0 or not os.path.exists(out):
            return {"ok": False, "reason": (p.stderr or p.stdout)[-300:]}
        from rdkit import Chem
        pts = []
        for m in Chem.SDMolSupplier(out, removeHs=False):
            if m is None:
                continue
            xyz = m.GetConformer().GetPositions()
            pts.append((float(m.GetProp("minimizedAffinity")), xyz.mean(0)))
            break
        ref_xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in ref.read_text().splitlines() if l.startswith("HETATM")])
        if not pts:
            return {"ok": False, "reason": "no pose"}
        return {"ok": True, "affinity": pts[0][0], "centroid_dev_A": round(float(np.linalg.norm(pts[0][1] - ref_xyz.mean(0))), 2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    g = GninaDocking(use_gnina=True, gpu_backend_mode="gnina")
    if not g.use_gnina:
        raise SystemExit("GNINA unavailable")
    pos, _ = load_master()
    rng = random.Random(5)
    jobs = []
    for taste in ("sweet", "umami"):
        P = sorted(pos[taste])
        rng.shuffle(P)
        P = P[:a.n]
        N = random_fragments([len(p) for p in P], set(P), rng)
        jobs += [(taste, s, 1) for s in P] + [(taste, s, 0) for s in N]
    uniq = sorted({j[1] for j in jobs})
    t0 = time.time()

    def one(s):
        try:
            r = g.dock_peptide(s, REC)
            return s, {"ok": bool(r and r.success), "affinity": r.affinity_score if r and r.success else None,
                       "cnn_affinity": r.cnn_affinity if r and r.success else None, "poses_in_pocket": r.poses_in_pocket if r else 0,
                       "failure": (r.failure_reason if r else "no result")}
        except Exception as exc:
            return s, {"ok": False, "failure": str(exc)}
    ctrl = control(g)
    print("control", ctrl, flush=True)
    with ThreadPoolExecutor(a.workers) as ex:
        res = dict(ex.map(one, uniq))
    print(f"docked {len(uniq)} in {time.time()-t0:.0f}s", flush=True)
    out = {"receptor": REC, "pdb": "9UTC", "control_sucralose_redock": ctrl, "sets": {}, "n_failed": sum(1 for v in res.values() if not v["ok"])}
    for taste in ("sweet", "umami"):
        sub = [j for j in jobs if j[0] == taste]
        y = [j[2] for j in sub]
        comps = {}
        for name, f in (("GNINA affinity", lambda r: -r["affinity"] if r["ok"] else np.nan),
                        ("CNN affinity", lambda r: r["cnn_affinity"] if r["ok"] else np.nan),
                        ("length (control)", None)):
            sc = [len(j[1]) for j in sub] if f is None else [f(res[j[1]]) for j in sub]
            r = auc_ci(y, sc)
            comps[name] = None if r is None else {"auc": round(r[0], 3), "ci": [round(r[1][0], 3), round(r[1][1], 3)], "n": r[2]}
        out["sets"][taste + " vs random"] = {"n_pos": sum(y), "n_neg": len(y) - sum(y), "components": comps,
                                              "transferred": taste == "umami"}
    od = B / "results" / "analysis"
    (od / "docking_human_sweet.json").write_text(json.dumps(out, indent=1))
    L = ["# Docking into the human sweet receptor structure (PDB 9UTC, sucralose bound)", "",
         f"Control: sucralose redocked: {json.dumps(ctrl)}", "", "AUC [95 % CI]; 0.5 = no discrimination.", "",
         "| actives vs random | n (+/-) | GNINA affinity | CNN affinity | length (control) |", "|---|---|---|---|---|"]
    for k, v in out["sets"].items():
        cells = ["n/a" if c is None else f"{c['auc']:.2f} [{c['ci'][0]:.2f}, {c['ci'][1]:.2f}]" for c in v["components"].values()]
        L.append(f"| {k}{' (transferred pocket)' if v['transferred'] else ''} | {v['n_pos']}/{v['n_neg']} | " + " | ".join(cells) + " |")
    (od / "docking_human_sweet.md").write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
