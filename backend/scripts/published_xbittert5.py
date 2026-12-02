#!/usr/bin/env python
"""Score the official BTP640 test peptides with the published xBitterT5-640 weights (cbbl-skku-org/xBitterT5-640, safetensors) using the authors' inference code.
Needs a clone of github.com/ndhieunguyen/xBitterT5 (--repo) and the chemistry-adapters package (--pkgs). Writes a json of per-peptide probabilities.
  python scripts/published_xbittert5.py --repo /tmp/hh_repos/xBitterT5 --pkgs /tmp/hh_pkgs --out /tmp/hh_out/xbittert5.json
"""
import argparse, json, sys
from pathlib import Path
import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
EXT = BACKEND / "data" / "peptides" / "external"


def read(fn):
    return [l.strip().upper() for l in open(EXT / fn) if l.strip() and not l.startswith(">")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True); ap.add_argument("--pkgs", required=True); ap.add_argument("--out", required=True); ap.add_argument("--ckpt", default="cbbl-skku-org/xBitterT5-640"); ap.add_argument("--test-csv", default="", help="csv with columns sequence,label (default: the official BTP640 test files)"); ap.add_argument("--tf", default="", help="directory with the transformers version the authors used (4.48.1)")
    a = ap.parse_args()
    sys.modules['torchvision'] = None   # the installed torchvision does not match torch; this text model does not use it
    if a.tf:
        sys.path.insert(0, a.tf)
    sys.path.insert(0, a.pkgs); sys.path.insert(0, a.repo)
    from inference import xBitterT5_predictor
    if a.test_csv:
        import pandas as pd
        df = pd.read_csv(a.test_csv)
        seqs, y, pos = [s.upper() for s in df["sequence"]], [int(v) for v in df["label"]], [s for s, v in zip(df["sequence"], df["label"]) if v == 1]
    else:
        pos, neg = read("iBitter_test-positive.fasta"), read("iBitter_test-negative.fasta")
        seqs = pos + neg
        y = [1] * len(pos) + [0] * len(neg)
    ck = a.ckpt
    p = xBitterT5_predictor(device="cuda", xBitterT5_640_ckpt=ck, xBitterT5_720_ckpt=ck)
    r = p.predict({i: s for i, s in enumerate(seqs)}, model_type="xBitterT5-640" if "640" in a.ckpt else "xBitterT5-720", batch_size=16)
    prob = [float(r[i][0]) for i in range(len(seqs))]
    pred = [int(r[i][1]) for i in range(len(seqs))]
    from sklearn.metrics import roc_auc_score, matthews_corrcoef, accuracy_score
    m = {"auc": roc_auc_score(y, prob), "acc": accuracy_score(y, pred), "mcc": matthews_corrcoef(y, pred), "n": len(y), "n_pos": len(pos)}
    Path(a.out).write_text(json.dumps({"seqs": seqs, "y": y, "prob": prob, "pred": pred, "metrics": m}))
    print(m)


if __name__ == "__main__":
    main()
