#!/usr/bin/env python
"""Build the docking decoy-calibration table and run the re-docking control for every pocket.

  python scripts/prepare_docking_pockets.py          # once
  python scripts/build_docking_calibration.py --per-bucket 25 --workers 8

For each pocket (casr, t1r1_t1r3[=sweet template], t2r) it docks N length-matched random fragments of real food
proteins per length bucket (2-3, 4-5, 6-8 residues) and stores affinity / CNN affinity; it also re-docks the
co-crystal ligand and reports its score and centroid deviation (a sanity check that the box and scoring work).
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

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from modules.discovery.candidates import parse_proteins  # noqa: E402
from modules.docking import gnina_wrapper as gw  # noqa: E402

BUCKETS = {"2-3": (2, 3), "4-5": (4, 5), "6-8": (6, 8)}
PROTEOMES = ["soy", "pea", "wheat", "chicken", "rice", "yeast", "salmon", "mushroom", "bovine_muscle"]
RECEPTORS = ["casr", "t1r1_t1r3", "t2r"]


def control(g: gw.GninaDocking, receptor: str) -> dict:
    pocket, ref = gw.pocket_files(receptor)
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "o.sdf")
        cmd = [g.gnina_path, "--receptor", str(pocket), "--ligand", str(ref), "--autobox_ligand", str(ref),
               "--autobox_add", str(gw.AUTOBOX_ADD), "--out", out, "--exhaustiveness", str(g.gnina_exhaustiveness),
               "--num_modes", str(g.gnina_num_modes), "--seed", "42", "--cpu", str(g.gnina_cpu_threads), "--no_gpu"]
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        res = g._parse(p, out, ref, 0, dict(peptide="control", receptor=receptor, structure_source="", structure_path=""))
    return {"success": res.success, "affinity": res.affinity_score, "cnn_score": res.cnn_score,
            "cnn_affinity": res.cnn_affinity, "centroid_dev_A": res.rmsd, "reason": res.failure_reason}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-bucket", type=int, default=25)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--receptors", default=",".join(RECEPTORS), help="comma-separated pockets to (re)build; the others keep their stored table")
    a = ap.parse_args()
    root = Path(__file__).resolve().parent.parent
    g = gw.GninaDocking(gpu_backend_mode="off")
    if not g.use_gnina:
        raise SystemExit("gnina not available")
    prots = []
    for n in PROTEOMES:
        f = root / "data" / "proteins" / f"{n}.fasta"
        if f.exists():
            prots += parse_proteins([f.read_text()])
    rng = random.Random(a.seed)

    def draw(bucket, n, exclude):
        lo, hi = BUCKETS[bucket]
        out = []
        while len(out) < n:
            _, s = prots[rng.randrange(len(prots))]
            L = rng.randint(lo, hi)
            if len(s) < L:
                continue
            i = rng.randrange(len(s) - L + 1)
            w = s[i:i + L]
            if w not in exclude and w not in out:
                out.append(w)
        return out

    decoys = {b: draw(b, a.per_bucket, set()) for b in BUCKETS}

    result = {"meta": {"built": time.strftime("%Y-%m-%d"), "per_bucket": a.per_bucket, "seed": a.seed,
                       "exhaustiveness": g.gnina_exhaustiveness, "num_modes": g.gnina_num_modes,
                       "gnina": g.gnina_path, "decoy_source": "random windows of real food proteomes (UniProt)"},
              "receptors": {}}
    path = root / "data" / "docking" / "calibration.json"
    if path.exists():                         # merge: rebuilding one pocket must never wipe the others (a killed run once left a partial file)
        prev = json.loads(path.read_text())
        result["receptors"] = prev.get("receptors", {})
        result["meta"]["note"] = prev.get("meta", {}).get("note", "")
    for rec in a.receptors.split(","):
        t0 = time.time()
        reasons = {}
        buckets, fails, tried = {}, 0, {b: set(seqs) for b, seqs in decoys.items()}
        todo = {b: list(seqs) for b, seqs in decoys.items()}
        for rnd in range(4):                       # failed decoys (timeout / no pose) are replaced by fresh length-matched ones, so the table
            jobs = [(b, s) for b, seqs in todo.items() for s in seqs]      # is not biased toward easy-to-dock fragments
            if not jobs:
                break
            with ThreadPoolExecutor(max_workers=a.workers) as ex:
                res = list(ex.map(lambda j: (j[0], j[1], g.dock_peptide(j[1], rec)), jobs))
            todo = {b: [] for b in BUCKETS}
            for b, s, r in res:
                if r is not None and r.success:
                    d = buckets.setdefault(b, {"affinity": [], "cnn_affinity": [], "peptides": []})
                    d["affinity"].append(r.affinity_score)
                    d["cnn_affinity"].append(r.cnn_affinity)
                    d["peptides"].append(s)
                else:
                    fails += 1
                    reason = (r.failure_reason if r is not None else "no result") or "unknown"
                    reasons[(b, reason)] = reasons.get((b, reason), 0) + 1
            for b in BUCKETS:
                missing = a.per_bucket - len(buckets.get(b, {}).get("affinity", []))
                if missing > 0:
                    new = draw(b, missing, tried[b])
                    tried[b].update(new)
                    todo[b] = new
        result["receptors"][rec] = {"buckets": buckets, "control": control(g, rec), "n_failed": fails,
                                    "n_replaced": fails,
                                    "failure_reasons": {f"{b}|{r_}": n for (b, r_), n in sorted(reasons.items())}}
        print(rec, {b: len(v["affinity"]) for b, v in buckets.items()}, "failed", fails,
              "control", result["receptors"][rec]["control"], f"{time.time()-t0:.0f}s", flush=True)
        result["receptors"][rec]["built"] = time.strftime("%Y-%m-%d")
        result["receptors"][rec]["rebuilt_with_retry"] = True
        (root / "data" / "docking").mkdir(exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(result, indent=1))
        tmp.replace(path)                     # atomic: readers never see a half-written table
    print("done")


if __name__ == "__main__":
    main()
