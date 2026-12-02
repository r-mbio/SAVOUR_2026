#!/usr/bin/env python
"""Retrain the sequence-only neural baselines (CNN and Transformer encoder) on the CLEAN split used everywhere else in the peptide paper.

The v1 CNN/Transformer (models/transformer_peptide) were trained on contaminated labels and their numbers are invalid. This script trains new ones from scratch with the same rows, the same
similarity-grouped split (seed 13), the same random-fragment negatives and the same sample weights as scripts/benchmark_baselines.py and benchmark_esm_ablation.py. One binary model per taste.
Nothing is chosen on the test split: the epoch and the learning rate / width are chosen on validation average precision; each configuration is run with 3 seeds; the test split is scored once
for the validation-selected configuration (all configurations are written to the json).

  python scripts/benchmark_neural.py [--boot 1000] [--seeds 3]
Outputs results/benchmark/neural_baselines.json and neural_baselines.md.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
import torch  # noqa: E402
import torch.nn as nn  # noqa: E402
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import metrics  # noqa: E402
from scripts.benchmark_esm_ablation import boot_auc  # noqa: E402

OUT = BACKEND / "results" / "benchmark"
CK = BACKEND / "models" / "neural_baselines"


def _f1(y, pred):
    tp = float(((y == 1) & pred).sum())
    return 2 * tp / max(1.0, float(pred.sum()) + float(y.sum()))
AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i + 1 for i, a in enumerate(AA)}
L = 64
DEV = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def enc(seqs):
    x = np.zeros((len(seqs), L), dtype=np.int64)
    for i, s in enumerate(seqs):
        for j, c in enumerate(s[:L]):
            x[i, j] = IDX.get(c, 0)
    return torch.tensor(x)


class CNN(nn.Module):
    def __init__(self, width, drop=0.3):
        super().__init__()
        self.e = nn.Embedding(21, 64, padding_idx=0)
        self.c1 = nn.Conv1d(64, width, 3, padding=1)
        self.c2 = nn.Conv1d(width, width, 3, padding=1)
        self.d = nn.Dropout(drop)
        self.h = nn.Sequential(nn.Linear(2 * width, 32), nn.ReLU(), nn.Dropout(drop), nn.Linear(32, 1))

    def forward(self, x):
        m = (x > 0).float().unsqueeze(1)
        e = self.d(self.e(x).transpose(1, 2))
        e = torch.relu(self.c2(torch.relu(self.c1(e))))
        mean = (e * m).sum(2) / m.sum(2).clamp(min=1)
        mx = (e - 1e4 * (1 - m)).max(2).values
        return self.h(torch.cat([mean, mx], 1)).squeeze(-1)


class TF(nn.Module):
    def __init__(self, width, drop=0.2):
        super().__init__()
        self.e = nn.Embedding(21, width, padding_idx=0)
        self.pos = nn.Embedding(L, width)
        layer = nn.TransformerEncoderLayer(width, 4, 2 * width, drop, batch_first=True)
        self.t = nn.TransformerEncoder(layer, 2)
        self.h = nn.Sequential(nn.Dropout(drop), nn.Linear(width, 1))

    def forward(self, x):
        pad = x == 0
        z = self.t(self.e(x) + self.pos(torch.arange(x.shape[1], device=x.device)), src_key_padding_mask=pad)
        m = (~pad).float().unsqueeze(-1)
        return self.h((z * m).sum(1) / m.sum(1).clamp(min=1)).squeeze(-1)


def fit(kind, width, lr, seed, Xtr, ytr, wtr, Xva, val_ap, Xte, epochs=60):
    torch.manual_seed(seed); np.random.seed(seed)
    net = (CNN(width) if kind == "cnn" else TF(width)).to(DEV)
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-2)
    pw = float((len(ytr) - ytr.sum()) / max(1, ytr.sum()))
    Xtr_d, ytr_d, wtr_d = Xtr.to(DEV), torch.tensor(ytr, dtype=torch.float32, device=DEV), torch.tensor(wtr, dtype=torch.float32, device=DEV)
    best = (-1, None, None, 0, None)
    n = len(ytr)
    for ep in range(epochs):
        net.train()
        perm = torch.randperm(n, device=DEV)
        for b in range(0, n, 128):
            i = perm[b:b + 128]
            lo = nn.functional.binary_cross_entropy_with_logits(net(Xtr_d[i]), ytr_d[i], reduction="none")
            lo = (lo * wtr_d[i] * torch.where(ytr_d[i] == 1, pw, 1.0)).mean()
            opt.zero_grad(); lo.backward(); opt.step()
        net.eval()
        with torch.no_grad():
            pv = net(Xva.to(DEV)).cpu().numpy()
        v = val_ap(pv)
        if v > best[0]:
            with torch.no_grad():
                best = (v, pv, net(Xte.to(DEV)).cpu().numpy(), ep + 1, {k: x.detach().cpu().clone() for k, x in net.state_dict().items()})
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--seeds", type=int, default=3)
    a = ap.parse_args()
    t0 = time.time()
    known, neg, _ = T.load_master()
    labeled, part, bg = T.make_split(known, neg, a.seed)
    rows = [(s, part[s], False) for s in labeled] + [(s, p, True) for p, ws in bg.items() for s in ws]
    metr = json.loads((BACKEND / "models" / "taste_v2" / "metrics.json").read_text())
    ref = json.loads((OUT / "esm_ablation.json").read_text())
    print(f"rows {len(rows)}; device {DEV}", flush=True)
    grid = [("cnn", w, lr) for w in (32, 64) for lr in (1e-3, 3e-3)] + [("transformer", w, lr) for w in (64, 128) for lr in (3e-4, 1e-3)]
    results = {"split": {p: sum(1 for r in rows if r[1] == p) for p in ("train", "val", "test")}, "protocol": __doc__.strip(), "tasks": {}}
    for task in T.TASKS:
        if task not in metr["tasks"]:
            continue

        def sel(p):
            R = [r for r in rows if r[1] == p]
            S = [r[0] for r in R]
            isbg = np.array([r[2] for r in R])
            y = np.array([1 if (not r[2] and task in known.get(r[0], ())) else 0 for r in R])
            ex = np.array([(not r[2]) and (r[0] in neg[task]) for r in R])
            w = np.where((y == 1) | isbg | ex, 1.0, 0.5)
            return S, y, isbg, ex, w
        Str, ytr, bgtr, extr, wtr = sel("train")
        Sva, yva, bgva, exva, _ = sel("val")
        Ste, yte, bgte, exte, _ = sel("test")
        Xtr, Xva, Xte = enc(Str), enc(Sva), enc(Ste)
        vap = lambda p: metrics(yva, p, bgva, exva).get("ap_bg", -1)
        runs = []
        for kind, w, lr in grid:
            for s in range(a.seeds):
                v, pv, pt, ep, sd = fit(kind, w, lr, s, Xtr, ytr, wtr, Xva, vap, Xte)
                runs.append({"kind": kind, "width": w, "lr": lr, "seed": s, "epoch": ep, "val_ap": v, "pv": pv, "pt": pt, "sd": sd})
            print(f"  {task} {kind} w{w} lr{lr}: val AP {np.mean([r['val_ap'] for r in runs[-a.seeds:]]):.3f} ({time.time() - t0:.0f}s)", flush=True)
        out = {"configs": [], "selected": {}}
        for kind in ("cnn", "transformer"):
            cfg = {}
            for r in runs:
                if r["kind"] == kind:
                    cfg.setdefault((r["width"], r["lr"]), []).append(r)
            for (w, lr), rr in cfg.items():
                mt = [metrics(yte, r["pt"], bgte, exte).get("auc_bg") for r in rr]
                out["configs"].append({"kind": kind, "width": w, "lr": lr, "val_ap": float(np.mean([r["val_ap"] for r in rr])), "test_auc_per_seed": mt})
            bw, blr = max(cfg, key=lambda k: np.mean([r["val_ap"] for r in cfg[k]]))   # chosen on validation only
            rr = cfg[(bw, blr)]
            pv_ens = np.mean([r["pv"] for r in rr], axis=0)
            thr = max(np.unique(pv_ens), key=lambda t: _f1(yva, pv_ens > t))             # operating point chosen on validation only
            CK.mkdir(parents=True, exist_ok=True)
            torch.save({"kind": kind, "width": bw, "task": task, "max_len": L, "threshold_logit": float(thr), "states": [r["sd"] for r in rr],
                        "test_auc_bg": None}, CK / f"{task}_{kind}.pt")
            pt = np.mean([r["pt"] for r in rr], axis=0)                                # seed ensemble of the validation-selected configuration
            mt = metrics(yte, pt, bgte, exte)
            ci, _ = boot_auc(yte, pt, bgte, n=a.boot)
            out["selected"][kind] = {"width": bw, "lr": blr, "epochs": [r["epoch"] for r in rr], "test": mt, "auc_ci": ci,
                                     "auc_single_seed_range": [float(min(metrics(yte, r["pt"], bgte, exte)["auc_bg"] for r in rr)), float(max(metrics(yte, r["pt"], bgte, exte)["auc_bg"] for r in rr))]}
        out["n_test_pos"] = int(yte.sum())
        results["tasks"][task] = out
    results["seconds"] = round(time.time() - t0)
    (OUT / "neural_baselines.json").write_text(json.dumps(results, indent=1))
    lines = ["# Sequence-only neural baselines retrained on the clean split", "", "AUC against random fragments (test), validation-selected configuration, seed ensemble of 3. 95 % bootstrap interval in brackets.", "",
             "| task | CNN | Transformer |", "|---|---|---|"]
    for t, o in results["tasks"].items():
        f = lambda k: f"{o['selected'][k]['test']['auc_bg']:.3f} [{o['selected'][k]['auc_ci'][0]:.3f}, {o['selected'][k]['auc_ci'][1]:.3f}]"
        lines.append(f"| {t} | {f('cnn')} | {f('transformer')} |")
    (OUT / "neural_baselines.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)


if __name__ == "__main__":
    main()
