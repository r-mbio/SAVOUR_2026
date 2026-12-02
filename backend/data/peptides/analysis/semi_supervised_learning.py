"""
Semi-supervised learning for peptide taste prediction
Uses pseudo-labeling to leverage unlabeled sequences from the TRAIN split only.

Leakage fix: this script previously pulled "unlabeled" candidates from val and test
splits too, pseudo-labeled them with a model, and saved the result as ground truth
into combined_semisupervised.csv -- which train_ensemble.py's default --data-dir glob
then trained on directly. That meant the deployed ensemble was trained on its own
literal test sequences, and its documented "Macro F1 = 0.986" was measuring
memorization, not generalization (see ESM2SeparateTastePredictor's docstring in
multitaste_model.py for the corrected, honestly-measured number). Held-out sequences
must never be pseudo-labeled or written to any file a training script can glob.
"""
import sys
sys.path.insert(0, '.')

import pandas as pd
import numpy as np
import torch
import torch.nn as nn
from sklearn.metrics import classification_report
from backend.models.transformer_peptide.train_cnn import SimpleCNN, encode_sequence

# Load models
print("Loading models for pseudo-labeling...")
cnn_model = torch.load('backend/models/transformer_peptide/torch_taste_model_final.pt',
                       map_location='cpu', weights_only=False)
cnn_model.eval()

# Held-out sequences (val + test) must never be pseudo-labeled or written to any
# file a training script might glob -- excluded up front, not just from the source
# split loop below, so this guard holds even if expanded_from_pmc.csv or some other
# future source happens to contain one of these sequences too.
held_out_sequences = set()
for held_out_split in ['val', 'test']:
    held_out_df = pd.read_csv(f'backend/data/peptides/analysis/splits/{held_out_split}.csv')
    held_out_sequences |= set(held_out_df['sequence'].astype(str).str.strip().str.upper())
print(f"Held-out (val+test) sequences excluded from pseudo-labeling: {len(held_out_sequences)}")

# Load unlabeled data from the TRAIN split only
print("Loading unlabeled data from train split...")
all_unlabeled = []
for split in ['train']:
    df = pd.read_csv(f'backend/data/peptides/analysis/splits/{split}.csv')
    unlabeled_mask = (df['kokumi'] == 0) & (df['umami'] == 0) & (df['bitter'] == 0)
    unlabeled = df[unlabeled_mask].copy()
    unlabeled['split'] = split
    all_unlabeled.append(unlabeled)
    print(f"  {split}: {unlabeled.shape[0]} unlabeled")

unlabeled = pd.concat(all_unlabeled, ignore_index=True)
print(f"Total unlabeled sequences: {len(unlabeled)}")

# Also load expanded_from_pmc.csv
expanded = pd.read_csv('backend/data/peptides/expanded_from_pmc.csv')
expanded_mask = (expanded['kokumi'] == 0) & (expanded['umami'] == 0) & (expanded['bitter'] == 0)
expanded_unlabeled = expanded[expanded_mask].copy()
expanded_unlabeled['split'] = 'expanded'
print(f"Expanded unlabeled: {len(expanded_unlabeled)}")

unlabeled = pd.concat([unlabeled, expanded_unlabeled], ignore_index=True)
print(f"Combined unlabeled: {len(unlabeled)}")

# Drop NaN sequences and anything overlapping the held-out val/test sets
unlabeled = unlabeled.dropna(subset=['sequence'])
unlabeled['sequence'] = unlabeled['sequence'].astype(str).str.strip().str.upper()
unlabeled = unlabeled[unlabeled['sequence'] != '']
n_before_holdout_filter = len(unlabeled)
unlabeled = unlabeled[~unlabeled['sequence'].isin(held_out_sequences)]
print(f"After cleaning: {len(unlabeled)} (excluded {n_before_holdout_filter - len(unlabeled)} held-out overlaps)")

# Generate pseudo-labels using model
print("\nGenerating pseudo-labels...")
pseudo_labels = []
valid_indices = []

with torch.no_grad():
    for idx, seq in enumerate(unlabeled['sequence']):
        try:
            x = encode_sequence(seq, max_len=64)
            x = torch.tensor(x, dtype=torch.long).unsqueeze(0)
            logits = cnn_model(x)
            probs = torch.sigmoid(logits).numpy()[0]
            pseudo_labels.append(probs)
            valid_indices.append(idx)
        except Exception as e:
            print(f"  Skipping sequence {idx}: {e}")

pseudo_labels = np.array(pseudo_labels)

# Apply confidence threshold for pseudo-labeling
CONFIDENCE_THRESHOLD = 0.85
print(f"\nApplying confidence threshold: {CONFIDENCE_THRESHOLD}")

for i, label in enumerate(['kokumi', 'umami', 'bitter']):
    high_conf_mask = pseudo_labels[:, i] > CONFIDENCE_THRESHOLD
    print(f"  {label}: {high_conf_mask.sum()} high-confidence pseudo-labels")

# Create pseudo-labeled dataset
print("\nCreating pseudo-labeled dataset...")
pseudo_dataset = unlabeled.iloc[valid_indices].copy()

for i, label in enumerate(['kokumi', 'umami', 'bitter']):
    pseudo_dataset[label] = (pseudo_labels[:, i] > CONFIDENCE_THRESHOLD).astype(int)

# Combine with original labeled data
print("Combining with labeled data...")
labeled = pd.read_csv('backend/data/peptides/combined_multilabel.csv')

# Filter to only high-confidence pseudo-labels
high_conf_any = (pseudo_labels > CONFIDENCE_THRESHOLD).any(axis=1)
high_conf_pseudo = pseudo_dataset[high_conf_any]

print(f"High-confidence pseudo-labeled: {len(high_conf_pseudo)}")
print(f"Original labeled: {len(labeled)}")

# Combine
combined = pd.concat([labeled, high_conf_pseudo[['sequence', 'kokumi', 'umami', 'bitter']]], ignore_index=True)
print(f"Combined dataset: {len(combined)} entries")

# Save -- deliberately NOT copied over combined_multilabel.csv (the literature-curated
# master file) and NOT included in train_ensemble.py's default --data-dir glob.
# Pseudo-labels are model output, not literature ground truth; they must stay in
# their own clearly-named file and require an explicit, reviewed opt-in to use for
# training, never an automatic glob. (This script used to overwrite
# combined_multilabel.csv with this output directly -- that was the leakage root
# cause: it also pulled candidates from val/test before the held-out filter above
# was added, so the literal test sequences ended up labeled and trained on.)
combined.to_csv('backend/data/peptides/combined_semisupervised.csv', index=False)
print("Saved to combined_semisupervised.csv (pseudo-labeled, NOT auto-included in training)")

# Show distribution
print("\n=== Dataset Distribution ===")
print(f"Kokumi: {combined['kokumi'].sum()} positive ({combined['kokumi'].mean()*100:.1f}%)")
print(f"Umami: {combined['umami'].sum()} positive ({combined['umami'].mean()*100:.1f}%)")
print(f"Bitter: {combined['bitter'].sum()} positive ({combined['bitter'].mean()*100:.1f}%)")
