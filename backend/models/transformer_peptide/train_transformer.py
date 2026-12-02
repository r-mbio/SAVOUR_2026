"""Train a small transformer on the existing peptide CSVs and save weights for `TorchTastePredictor`.

Usage:
    PYTHONPATH=. python3 backend/models/transformer_peptide/train_transformer.py --data-dir backend/data/peptides --out backend/models/transformer_peptide/torch_taste_model.pt
"""
import argparse
from pathlib import Path
import csv
import random
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
from .model import PeptideTransformer, encode_sequence
from backend.modules.taste.sweet_scorer import score_sweet


class PeptideCSV(Dataset):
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
                    # read multilabel columns if present
                    kok = int(r.get("kokumi", 0)) if r.get("kokumi") is not None else 0
                    uma = int(r.get("umami", 0)) if r.get("umami") is not None else 0
                    bit = int(r.get("bitter", 0)) if r.get("bitter") is not None else 0
                    sweet_raw = r.get("sweet")
                    sweet = int(float(sweet_raw)) if sweet_raw not in (None, "") else int(score_sweet(seq)["sweet_score"] >= 0.5)
                    self.samples.append((seq, (kok, uma, bit, sweet)))

    def __len__(self):
        return len(self.samples)

    def __getitem__(self, idx):
        seq, label = self.samples[idx]
        x = torch.tensor(encode_sequence(seq, max_len=self.max_len), dtype=torch.long)
        # label is a tuple of four ints (kokumi, umami, bitter, sweet)
        import torch as _torch
        y = _torch.tensor(list(label), dtype=_torch.float32)
        return x, y


def collate_fn(batch):
    xs = torch.stack([b[0] for b in batch])
    ys = torch.stack([b[1] for b in batch])
    return xs, ys


def train(args):
    files = [str(p) for p in Path(args.data_dir).glob("*.csv")]
    ds = PeptideCSV(files, max_len=args.max_len)
    if len(ds) == 0:
        print("No training data found in", args.data_dir)
        return 1
    dl = DataLoader(ds, batch_size=args.batch_size, shuffle=True, collate_fn=collate_fn)
    model = PeptideTransformer(embed_dim=args.embed_dim, out_dim=4, max_len=args.max_len)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.to(device)
    opt = torch.optim.Adam(model.parameters(), lr=args.lr)
    loss_fn = nn.BCEWithLogitsLoss()

    for epoch in range(args.epochs):
        model.train()
        total = 0.0
        for x, y in dl:
            x = x.to(device)
            y = y.to(device)
            out = model(x)
            loss = loss_fn(out, y)
            opt.zero_grad()
            loss.backward()
            opt.step()
            total += loss.item() * x.size(0)
        print(f"Epoch {epoch+1}/{args.epochs} loss={total/len(ds):.4f}")

    # Save full model for TorchTastePredictor to load
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    torch.save(model, args.out)
    print("Saved model to", args.out)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default="backend/data/peptides", help="CSV folder with peptide data")
    parser.add_argument("--out", default="backend/models/transformer_peptide/torch_taste_model.pt")
    parser.add_argument("--epochs", type=int, default=10)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--max-len", type=int, default=64)
    parser.add_argument("--embed-dim", type=int, default=64)
    args = parser.parse_args()
    raise SystemExit(train(args))
