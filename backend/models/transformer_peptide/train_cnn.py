"""Simpler model with data augmentation for better generalization on small classes."""
import argparse
from pathlib import Path
import csv
import random
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from backend.models.transformer_peptide.model import encode_sequence
from backend.modules.taste.sweet_scorer import score_sweet

AA_VOCAB = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i + 1 for i, a in enumerate(AA_VOCAB)}

class SimpleCNN(nn.Module):
    """Simpler CNN model that generalizes better on small datasets."""
    def __init__(self, embed_dim=128, num_classes=3, max_len=64, dropout=0.3):
        super().__init__()
        self.embed = nn.Embedding(len(AA_VOCAB) + 1, embed_dim, padding_idx=0)
        self.conv1 = nn.Conv1d(embed_dim, 64, kernel_size=3, padding=1)
        self.conv2 = nn.Conv1d(64, 32, kernel_size=3, padding=1)
        self.pool = nn.AdaptiveAvgPool1d(1)
        self.dropout = nn.Dropout(dropout)
        self.classifier = nn.Sequential(
            nn.Linear(32, 16),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(16, num_classes),
        )

    def forward(self, x):
        e = self.embed(x)  # [B, L, D]
        e = e.transpose(1, 2)  # [B, D, L]
        e = self.dropout(e)
        e = torch.relu(self.conv1(e))
        e = torch.relu(self.conv2(e))
        e = self.pool(e).squeeze(-1)  # [B, 32]
        out = self.classifier(e)
        return out

class PeptideCSV(Dataset):
    def __init__(self, csv_files, max_len=64, augment=False):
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
                    # Augment: random mutations for small classes
                    if augment and (kok or uma or bit or sweet):
                        for _ in range(2):  # 2 augmented copies
                            aug_seq = self._augment(seq)
                            self.samples.append((aug_seq, (kok, uma, bit, sweet)))

    def _augment(self, seq):
        """Random point mutations."""
        if len(seq) < 3:
            return seq
        aa = list(AA_VOCAB)
        idx = random.randint(0, len(seq)-1)
        new_aa = random.choice(aa)
        return seq[:idx] + new_aa + seq[idx+1:]

    def __len__(self):
        return len(self.samples)

    def __getitem__(self, idx):
        seq, label = self.samples[idx]
        x = torch.tensor(encode_sequence(seq, max_len=self.max_len), dtype=torch.long)
        y = torch.tensor(list(label), dtype=torch.float32)
        return x, y

def collate_fn(batch):
    xs = torch.stack([b[0] for b in batch])
    ys = torch.stack([b[1] for b in batch])
    return xs, ys

def compute_class_weights(labels):
    weights = []
    for i in range(len(labels[0]) if labels else 4):
        pos = sum(1 for l in labels if l[i] == 1)
        neg = sum(1 for l in labels if l[i] == 0)
        w = (pos + neg) / (2.0 * max(pos, 1))
        weights.append(w)
    return weights

def train(args):
    # combined_semisupervised.csv is deliberately excluded: it is MODEL pseudo-labeled
    # output (see semi_supervised_learning.py), not literature ground truth, and was
    # the root cause of train/test leakage in an earlier version of this pipeline --
    # it must never be picked up by a default glob.
    files = [str(p) for p in Path(args.data_dir).glob("*.csv") if p.name != "combined_semisupervised.csv"]
    ds = PeptideCSV(files, max_len=args.max_len, augment=True)
    if len(ds) == 0:
        print("No training data found in", args.data_dir)
        return 1
    dl = DataLoader(ds, batch_size=args.batch_size, shuffle=True, collate_fn=collate_fn)
    model = SimpleCNN(embed_dim=args.embed_dim, num_classes=4, max_len=args.max_len, dropout=args.dropout)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.to(device)
    opt = torch.optim.Adam(model.parameters(), lr=args.lr, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, mode='min', factor=0.5, patience=10)
    
    labels = [s[1] for s in ds.samples]
    cw = compute_class_weights(labels)
    print(f"Class weights: kokumi={cw[0]:.2f}, umami={cw[1]:.2f}, bitter={cw[2]:.2f}, sweet={cw[3]:.2f}")
    
    pos_weight = torch.tensor(cw, dtype=torch.float32).to(device)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight)

    best_loss = float('inf')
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
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            total += loss.item() * x.size(0)
        avg_loss = total / len(ds)
        scheduler.step(avg_loss)
        print(f"Epoch {epoch+1}/{args.epochs} loss={avg_loss:.4f}")
        if avg_loss < best_loss:
            best_loss = avg_loss
            Path(args.out).parent.mkdir(parents=True, exist_ok=True)
            torch.save(model, args.out)
            print(f"  > Saved best model to {args.out}")
    return 0

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default="backend/data/peptides", help="CSV folder")
    parser.add_argument("--out", default="backend/models/transformer_peptide/torch_taste_model_final.pt")
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--max-len", type=int, default=64)
    parser.add_argument("--embed-dim", type=int, default=128)
    parser.add_argument("--dropout", type=float, default=0.3)
    args = parser.parse_args()
    raise SystemExit(train(args))
