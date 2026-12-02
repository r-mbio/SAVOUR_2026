#!/usr/bin/env python
"""How much does near-duplicate leakage inflate accuracy on the OFFICIAL iUmami / iBitter test sets?

Each official test peptide is labelled 'shared' if it shares a 5-mer with any training peptide of the same task (>= 5 residues), otherwise 'novel'
(the property our similarity-grouped split enforces by construction). The same models as scripts/model_v3_experiment.py (the taste_v2 recipe and the stacked
ensemble) are trained on the official training file and their accuracy is reported on all / shared / novel test peptides (threshold from out-of-fold
training scores; the test set is not used to choose anything).

  python scripts/official_leakage_analysis.py
Writes results/benchmark/official_leakage.{json,md}.
"""
import json
import sys
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from scripts.model_v3_experiment import blocks, get_embeddings, run_pipeline, T  # noqa: E402
from scripts.benchmark_baselines import aac_dpc  # noqa: E402
from scripts.benchmark_official import FILES, best_threshold, cls_metrics, read  # noqa: E402


def kmers(s, k=5):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def main():
    from sklearn.model_selection import StratifiedKFold
    known, neg, _ = T.load_master()
    labeled, part, bg = T.make_split(known, neg, 13)
    seqs_split = list(labeled) + [w for ws in bg.values() for w in ws]
    official = {t: ({"train": (read(a), read(b)), "test": (read(c), read(d))}) for t, (a, b, c, d) in FILES.items()}
    allseq = set(seqs_split) | {s for d in official.values() for p in d.values() for l in p for s in l}
    E = get_embeddings(allseq)
    seqs = sorted(allseq)
    LF = T.lit_features(seqs)
    AD = dict(zip(seqs, aac_dpc(seqs)))
    out = {}
    for task, d in official.items():
        (trp, trn), (tep, ten) = d["train"], d["test"]
        S_tr, S_te = trp + trn, tep + ten
        ytr = np.array([1] * len(trp) + [0] * len(trn))
        yte = np.array([1] * len(tep) + [0] * len(ten))
        layer = 33 if task == "umami" else 22
        Btr, Bte = blocks(S_tr, E, LF, AD, layer), blocks(S_te, E, LF, AD, layer)
        folds = list(StratifiedKFold(5, shuffle=True, random_state=0).split(np.zeros(len(ytr)), ytr))
        oof, te, _ = run_pipeline(Btr, ytr, np.ones(len(ytr)), Bte, folds)
        trk = set().union(*[kmers(s) for s in S_tr if len(s) >= 5])
        shared = np.array([len(s) >= 5 and bool(kmers(s) & trk) for s in S_te])
        rows = {}
        for name in ("esm2_lit", "rf", "stack"):
            thr = best_threshold(ytr, oof[name])
            sub = {}
            for lab, m in (("all", np.ones(len(yte), bool)), ("shared a 5-mer with training", shared), ("no shared 5-mer (grouped-split-like)", ~shared)):
                if m.sum() >= 10 and len(set(yte[m])) == 2:
                    r = cls_metrics(yte[m], te[name][m], thr)
                    sub[lab] = {"n": int(m.sum()), "acc": r["acc"], "mcc": r["mcc"], "auc": r["auc"]}
            rows[name] = sub
        out[task] = {"n_test": len(S_te), "share_shared_5mer": float(shared.mean()), "methods": rows}
        print(task, json.dumps({n: {k: (round(v["acc"], 3), v["n"]) for k, v in s.items()} for n, s in rows.items()}), flush=True)
    d = BACKEND / "results" / "benchmark"
    (d / "official_leakage.json").write_text(json.dumps(out, indent=2))
    L = ["# Near-duplicate leakage in the official benchmark test sets", "",
         "Accuracy / MCC / AUC of models trained on the official training file, on all official test peptides and on the part that shares (or does not share) a 5-mer with the training peptides.", ""]
    for task, v in out.items():
        L += [f"**{task}** ({v['n_test']} test peptides; {v['share_shared_5mer']:.0%} share a 5-mer with a training peptide)", "", "| Model | Test subset | n | ACC | MCC | AUC |", "|---|---|---|---|---|---|"]
        for name, sub in v["methods"].items():
            for lab, r in sub.items():
                L.append(f"| {name} | {lab} | {r['n']} | {r['acc']:.3f} | {r['mcc']:.3f} | {r['auc']:.3f} |")
        L.append("")
    (d / "official_leakage.md").write_text("\n".join(L))


if __name__ == "__main__":
    main()
