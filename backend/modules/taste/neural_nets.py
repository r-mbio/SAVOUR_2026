"""Sequence-only networks for taste scoring (CNN and Transformer encoder), retrained on the clean split by scripts/benchmark_neural.py.

The layer definitions must stay identical to the ones in that script: the saved state dicts are loaded into these classes.
"""
import numpy as np
import torch
import torch.nn as nn

AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i + 1 for i, a in enumerate(AA)}
L = 64


def encode(seqs):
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


def build(kind, width):
    return CNN(width) if kind == "cnn" else TF(width)
