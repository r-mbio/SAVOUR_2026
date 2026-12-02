"""
Ensemble model combining CNN + Transformer for peptide taste prediction.
Averages predictions from both models for better generalization.
"""
import argparse
from pathlib import Path
import csv
import random
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from backend.models.transformer_peptide.model import encode_sequence, PeptideTransformer
from backend.models.transformer_peptide.train_cnn import SimpleCNN, PeptideCSV as CNNDataset, collate_fn, compute_class_weights
from backend.modules.taste.sweet_scorer import score_sweet

AA_VOCAB = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i + 1 for i, a in enumerate(AA_VOCAB)}

class PeptideTransformerDataset(Dataset):
    """Dataset for transformer (no augmentation)."""
    def __init__(self, csv_files, max_len=64):
        self.samples = []
        self.max_len = max_len
        for f in csv_files:
            p = Path(f)
            if not p.exists():
                continue
            with open(p) as fh:
                reader = csv.DictReader(fh)
                for r in reader:
                    seq = r.get("sequence", "").strip().upper()
                    if not seq:
                        continue
                    kok = int(r.get("kokumi", 0))
                    uma = int(r.get("umami", 0))
                    bit = int(r.get("bitter", 0))
                    sweet_raw = r.get("sweet")
                    sweet = int(float(sweet_raw)) if sweet_raw not in (None, "") else int(score_sweet(seq)["sweet_score"] >= 0.5)
                    self.samples.append((seq, (kok, uma, bit, sweet)))

    def __len__(self):
        return len(self.samples)

    def __getitem__(self, idx):
        seq, label = self.samples[idx]
        x = torch.tensor(encode_sequence(seq, max_len=self.max_len), dtype=torch.long)
        y = torch.tensor(list(label), dtype=torch.float32)
        return x, y

def train_ensemble(args):
    """Train both CNN and Transformer, then save ensemble."""
    # combined_semisupervised.csv is deliberately excluded: it is MODEL pseudo-labeled
    # output (see semi_supervised_learning.py), not literature ground truth, and was
    # the root cause of train/test leakage in an earlier version of this pipeline --
    # it must never be picked up by a default glob.
    files = [str(p) for p in Path(args.data_dir).glob("*.csv") if p.name != "combined_semisupervised.csv"]
    
    # --- Train CNN ---
    print("=" * 50)
    print("Training CNN...")
    print("=" * 50)
    cnn_ds = CNNDataset(files, max_len=args.max_len, augment=True)
    cnn_dl = DataLoader(cnn_ds, batch_size=args.batch_size, shuffle=True, collate_fn=collate_fn)
    cnn_model = SimpleCNN(embed_dim=args.embed_dim, num_classes=4, max_len=args.max_len, dropout=args.dropout)
    
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    cnn_model.to(device)
    
    cnn_opt = torch.optim.Adam(cnn_model.parameters(), lr=args.lr, weight_decay=1e-4)
    cnn_scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(cnn_opt, mode='min', factor=0.5, patience=10)
    
    cnn_labels = [s[1] for s in cnn_ds.samples]
    cnn_cw = compute_class_weights(cnn_labels)
    print(f"CNN Class weights: kokumi={cnn_cw[0]:.2f}, umami={cnn_cw[1]:.2f}, bitter={cnn_cw[2]:.2f}, sweet={cnn_cw[3]:.2f}")
    
    cnn_pos_weight = torch.tensor(cnn_cw, dtype=torch.float32).to(device)
    cnn_loss_fn = nn.BCEWithLogitsLoss(pos_weight=cnn_pos_weight)
    
    cnn_best_loss = float('inf')
    for epoch in range(args.epochs):
        cnn_model.train()
        total = 0.0
        for x, y in cnn_dl:
            x = x.to(device)
            y = y.to(device)
            out = cnn_model(x)
            loss = cnn_loss_fn(out, y)
            cnn_opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(cnn_model.parameters(), 1.0)
            cnn_opt.step()
            total += loss.item() * x.size(0)
        avg_loss = total / len(cnn_ds)
        cnn_scheduler.step(avg_loss)
        if (epoch + 1) % 10 == 0:
            print(f"  CNN Epoch {epoch+1}/{args.epochs} loss={avg_loss:.4f}")
        if avg_loss < cnn_best_loss:
            cnn_best_loss = avg_loss
            torch.save(cnn_model, args.cnn_out)
    print(f"CNN best loss: {cnn_best_loss:.4f}")
    
    # --- Train Transformer ---
    print("\n" + "=" * 50)
    print("Training Transformer...")
    print("=" * 50)
    trans_ds = PeptideTransformerDataset(files, max_len=args.max_len)
    trans_dl = DataLoader(trans_ds, batch_size=args.batch_size, shuffle=True, collate_fn=collate_fn)
    trans_model = PeptideTransformer(embed_dim=args.trans_embed_dim, nhead=4, num_layers=2,
                                     dim_feedforward=128, dropout=0.1, max_len=args.max_len, out_dim=4)
    trans_model.to(device)
    
    trans_opt = torch.optim.Adam(trans_model.parameters(), lr=args.lr, weight_decay=1e-4)
    trans_scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(trans_opt, mode='min', factor=0.5, patience=10)
    
    trans_labels = [s[1] for s in trans_ds.samples]
    trans_cw = compute_class_weights(trans_labels)
    print(f"Transformer Class weights: kokumi={trans_cw[0]:.2f}, umami={trans_cw[1]:.2f}, bitter={trans_cw[2]:.2f}, sweet={trans_cw[3]:.2f}")
    
    trans_pos_weight = torch.tensor(trans_cw, dtype=torch.float32).to(device)
    trans_loss_fn = nn.BCEWithLogitsLoss(pos_weight=trans_pos_weight)
    
    trans_best_loss = float('inf')
    for epoch in range(args.epochs):
        trans_model.train()
        total = 0.0
        for x, y in trans_dl:
            x = x.to(device)
            y = y.to(device)
            out = trans_model(x)
            loss = trans_loss_fn(out, y)
            trans_opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(trans_model.parameters(), 1.0)
            trans_opt.step()
            total += loss.item() * x.size(0)
        avg_loss = total / len(trans_ds)
        trans_scheduler.step(avg_loss)
        if (epoch + 1) % 10 == 0:
            print(f"  Transformer Epoch {epoch+1}/{args.epochs} loss={avg_loss:.4f}")
        if avg_loss < trans_best_loss:
            trans_best_loss = avg_loss
            torch.save(trans_model, args.trans_out)
    print(f"Transformer best loss: {trans_best_loss:.4f}")
    
    # --- Save Ensemble Config ---
    print("\n" + "=" * 50)
    print("Saving ensemble config...")
    print("=" * 50)
    ensemble_config = {
        'models': {
            'cnn': args.cnn_out,
            'transformer': args.trans_out,
        },
        'weights': {
            'cnn': 0.5,
            'transformer': 0.5,
        },
        'max_len': args.max_len,
        'labels': ['kokumi', 'umami', 'bitter', 'sweet'],
    }
    torch.save(ensemble_config, args.ensemble_out)
    print(f"Ensemble config saved to {args.ensemble_out}")
    print(f"CNN model: {args.cnn_out}")
    print(f"Transformer model: {args.trans_out}")
    
    return 0

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default="backend/data/peptides", help="CSV folder")
    parser.add_argument("--cnn-out", default="backend/models/transformer_peptide/torch_taste_model_cnn.pt")
    parser.add_argument("--trans-out", default="backend/models/transformer_peptide/torch_taste_model_transformer.pt")
    parser.add_argument("--ensemble-out", default="backend/models/transformer_peptide/ensemble_config.pt")
    parser.add_argument("--epochs", type=int, default=150)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--max-len", type=int, default=64)
    parser.add_argument("--embed-dim", type=int, default=128)
    parser.add_argument("--trans-embed-dim", type=int, default=64)
    parser.add_argument("--dropout", type=float, default=0.3)
    args = parser.parse_args()
    raise SystemExit(train_ensemble(args))
