import torch
import torch.nn as nn

AA_VOCAB = "ACDEFGHIKLMNPQRSTVWY"  # 20 canonical AAs
AA_TO_IDX = {a: i + 1 for i, a in enumerate(AA_VOCAB)}  # 0 reserved for padding


class PeptideTransformer(nn.Module):
    def __init__(self, embed_dim=64, nhead=4, num_layers=2, dim_feedforward=128, dropout=0.1, max_len=128, out_dim=3):
        super().__init__()
        self.embed = nn.Embedding(len(AA_VOCAB) + 1, embed_dim, padding_idx=0)
        encoder_layer = nn.TransformerEncoderLayer(d_model=embed_dim, nhead=nhead, dim_feedforward=dim_feedforward, dropout=dropout)
        self.transformer = nn.TransformerEncoder(encoder_layer, num_layers=num_layers)
        self.pos_emb = nn.Embedding(max_len, embed_dim)
        self.pool = nn.AdaptiveAvgPool1d(1)
        self.classifier = nn.Sequential(
            nn.Linear(embed_dim, embed_dim//2),
            nn.ReLU(),
            nn.Linear(embed_dim//2, out_dim),
        )

    def forward(self, x):
        # x: LongTensor [B, L]
        positions = torch.arange(x.size(1), device=x.device).unsqueeze(0).expand_as(x)
        e = self.embed(x) + self.pos_emb(positions)
        # transformer expects [L, B, D]
        t = self.transformer(e.transpose(0, 1))
        # [L, B, D] -> [B, D, L]
        t2 = t.transpose(0, 1).transpose(1, 2)
        pooled = self.pool(t2).squeeze(-1)
        out = self.classifier(pooled)
        return out


def encode_sequence(seq: str, max_len: int = 128):
    idxs = [AA_TO_IDX.get(a, 0) for a in seq[:max_len]]
    if len(idxs) < max_len:
        idxs = idxs + [0] * (max_len - len(idxs))
    return idxs
