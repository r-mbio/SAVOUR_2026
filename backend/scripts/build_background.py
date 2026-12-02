#!/usr/bin/env python
"""Build the background score distribution used to calibrate discovery.

Samples random windows (length 2-8) from real proteomes in data/proteins/, scores them with
the full model stack, and stores the per-axis scores. At discovery time a candidate's score
is compared with this null distribution (same length), giving a percentile / empirical
p-value and the expected number of chance hits — so "0.93 kokumi" can be read as "better than
97 % of random protein fragments" instead of an uncalibrated probability.

  python scripts/build_background.py --n 24000 --seed 7
"""
import argparse
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()

from modules.discovery import scoring  # noqa: E402
from modules.discovery.candidates import parse_proteins  # noqa: E402
from modules.taste.multitaste_model import get_scoring_backend, initialize_models  # noqa: E402

WHOLE_PROTEOMES = ["soy", "pea", "wheat", "chicken", "rice", "yeast", "salmon", "mushroom", "bovine_muscle"]
AXES = ["umami", "kokumi", "sweet", "mouthfulness", "meaty", "brothy"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30000)
    ap.add_argument("--min-len", type=int, default=2)
    ap.add_argument("--max-len", type=int, default=20)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default="data/background/background_windows.npz")
    a = ap.parse_args()

    root = Path(__file__).resolve().parent.parent
    initialize_models(root / "data" / "seed")
    backend = get_scoring_backend()
    print("scoring backend:", backend, flush=True)

    proteins = []
    used = []
    for name in WHOLE_PROTEOMES:
        f = root / "data" / "proteins" / f"{name}.fasta"
        if f.exists():
            ps = parse_proteins([f.read_text()])
            proteins += ps
            used.append(f"{name}:{len(ps)}")
    rng = random.Random(a.seed)
    lens = list(range(a.min_len, a.max_len + 1))
    per_len = a.n // len(lens)
    seqs = []
    seen = set()
    for L in lens:
        got = 0
        tries = 0
        while got < per_len and tries < per_len * 20:
            tries += 1
            _, s = proteins[rng.randrange(len(proteins))]
            if len(s) < L:
                continue
            i = rng.randrange(0, len(s) - L + 1)
            w = s[i:i + L]
            if w in seen and L <= 3:      # short windows legitimately repeat; keep one of each
                continue
            seen.add(w)
            seqs.append(w)
            got += 1
    print(f"{len(seqs)} windows from {len(proteins)} proteins ({', '.join(used)})", flush=True)

    ax = np.zeros((len(seqs), len(AXES)), dtype=np.float32)
    bitter = np.zeros(len(seqs), dtype=np.float32)
    tox = np.zeros(len(seqs), dtype=np.float32)
    t0 = time.time()
    for i, s in enumerate(seqs):
        ps = scoring.deep_score(s, 0.0, 0.0, "custom")
        ax[i] = [ps.axes[k] for k in AXES]
        bitter[i] = ps.bitter
        tox[i] = ps.toxicity
        if (i + 1) % 2000 == 0:
            print(f"  {i+1}/{len(seqs)}  {time.time()-t0:.0f}s", flush=True)

    out = root / a.out
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out, seqs=np.array(seqs), lengths=np.array([len(s) for s in seqs], dtype=np.int16),
        axes=ax.astype(np.float16), axis_names=np.array(AXES), bitter=bitter.astype(np.float16),
        toxicity=tox.astype(np.float16),
        meta=json.dumps({"backend": backend, "seed": a.seed, "n": len(seqs), "sources": used,
                         "built": time.strftime("%Y-%m-%d")}),
    )
    print("wrote", out, f"({out.stat().st_size/1e6:.2f} MB)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
