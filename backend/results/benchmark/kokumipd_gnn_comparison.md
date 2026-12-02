# KokumiPD GNN on our kokumi test split (internal comparison, r5)

Model: KokumiPD WeaveGNN (`kn_gnn.pth`, github.com/heyigacu/KokumiPD, no licence stated, so the scores are kept for internal comparison and are not redistributed in reports). Weights loaded with `weights_only=True`; code run unmodified in an isolated venv (torch 2.2.1 CPU, dgl 2.1.0), except that the unused `e3fp` import was stubbed. Peptide SMILES from RDKit `MolFromSequence`.

Test set: 38 held-out kokumi positives vs 510 random protein fragments (same split as `models/taste_v2`).

| model | AUC | AP |
|---|---|---|
| SAVOUR kokumi (r5) | 0.842 | 0.492 |
| KokumiPD GNN | 0.601 | 0.114 |

Caveats: the GNN was trained on 285 kokumi compounds vs other-taste molecules (paper AUC 0.94 on that task), so it is a different task; its training set contains many of our test positives (which favours it, not us); it was not built for peptide-vs-fragment ranking. Sanity check on its own `test_smiles.csv`: gamma-Glu-Gln scores 1.0, glucose 0.02. Per-peptide scores: `kokumipd_gnn_scores.csv`.
