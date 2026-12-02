#!/usr/bin/env python
"""Retrain xBitterT5 (the authors' code, hyperparameters and base model) on our grouped cross-validation folds of the bitter data, one fold per process.

The folds are those of scripts/benchmark_bitter_cv.py (same data, same groups, StratifiedGroupKFold(5, shuffle, random_state=0)). Each fold trains on the other four folds with the
authors' settings (BioT5+ large, last three decoder blocks + head, sequence + SELFIES input, lr 5e-4, batch 8, 50 epochs, dropout 0.05) and the model at the LAST epoch scores the held-out fold
(no checkpoint is selected on the held-out fold). Writes per-peptide probabilities.

  python scripts/xbittert5_cv.py --fold 0 --repo /tmp/hh_repos/xBitterT5 --pkgs /tmp/hh_pkgs --tf /tmp/hh_tf --base /tmp/hh_models/biot5-plus-large --btp720 <dir> --out /tmp/hh_out/xbit_cv
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fold", type=int, required=True)
    ap.add_argument("--repo", required=True); ap.add_argument("--pkgs", required=True); ap.add_argument("--tf", required=True)
    ap.add_argument("--base", required=True); ap.add_argument("--btp720", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--epochs", type=int, default=50)
    a = ap.parse_args()
    sys.modules["torchvision"] = None
    sys.path.insert(0, a.tf); sys.path.insert(0, a.pkgs); sys.path.insert(0, a.repo)
    import pandas as pd
    import selfies as sf
    from chemistry_adapters.amino_acids import AminoAcidAdapter
    from datasets import Dataset
    from sklearn.model_selection import StratifiedGroupKFold
    from transformers import DataCollatorWithPadding, Trainer, TrainingArguments, set_seed
    from scripts import train_taste_v2 as T
    from scripts.benchmark_bitter_cv import load_data
    from src.model import prepare_model, prepare_tokenizer
    from src.data import create_dataset_from_dataframe

    seqs, y, _ = load_data(a.btp720)
    gid = T.group_ids(seqs)
    groups = np.array([gid[s] for s in seqs])
    folds = list(StratifiedGroupKFold(5, shuffle=True, random_state=0).split(seqs, y, groups))
    tr, te = folds[a.fold]
    ad = AminoAcidAdapter()

    def frame(idx):
        sm = [ad.convert_amino_acid_sequence_to_smiles(seqs[i]) for i in idx]
        return pd.DataFrame({"sequence": [seqs[i] for i in idx], "selfies": [sf.encoder(s) for s in sm], "label": [int(y[i]) for i in idx]})
    out = Path(a.out) / f"fold_{a.fold}"
    out.mkdir(parents=True, exist_ok=True)
    frame(tr).to_csv(out / "train.csv", index=False); frame(te).to_csv(out / "test.csv", index=False)

    class A:                                                          # the authors' defaults (config.py), our paths
        pass
    args = A()
    args.cache_dir = str(out / "cache"); args.pretrained_name = a.base; args.accelerator = "cuda"; args.trainable_layers = ["21", "22", "23"]
    args.chosen_features = ["sequence", "selfies"]; args.dropout = 0.05; args.seed = 0; args.max_sequence_length = 1024
    set_seed(0)
    tok = prepare_tokenizer(args)
    model = prepare_model(args)
    ds = {s: create_dataset_from_dataframe(str(out / f"{s}.csv"), a.base, args.chosen_features) for s in ("train", "test")}
    tk = {s: d.map(lambda x: tok(x["text"], truncation=True), batched=True) for s, d in ds.items()}
    tk["train"] = tk["train"].shuffle(0)
    targs = TrainingArguments(output_dir=str(out / "ckpt"), learning_rate=5e-4, per_device_train_batch_size=8, per_device_eval_batch_size=16, num_train_epochs=a.epochs, weight_decay=0.01,
                              eval_strategy="no", save_strategy="no", load_best_model_at_end=False, warmup_ratio=0.05, report_to="none", seed=0, bf16=True)
    trainer = Trainer(model=model, args=targs, train_dataset=tk["train"], processing_class=tok, data_collator=DataCollatorWithPadding(tok))
    trainer.train()
    logits = trainer.predict(tk["test"]).predictions
    logits = logits[0] if isinstance(logits, tuple) else logits
    p = np.exp(logits - logits.max(1, keepdims=True)); p = p / p.sum(1, keepdims=True)
    from sklearn.metrics import roc_auc_score
    yt = y[te]
    res = {"fold": a.fold, "idx": [int(i) for i in te], "seqs": [seqs[i] for i in te], "y": [int(v) for v in yt], "prob": [float(v) for v in p[:, 1]], "auc": float(roc_auc_score(yt, p[:, 1]))}
    (out / "preds.json").write_text(json.dumps(res))
    print(f"fold {a.fold}: AUC {res['auc']:.3f} (n={len(te)})", flush=True)


if __name__ == "__main__":
    main()
