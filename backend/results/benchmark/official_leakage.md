# Near-duplicate leakage in the official benchmark test sets

Accuracy / MCC / AUC of models trained on the official training file, on all official test peptides and on the part that shares (or does not share) a 5-mer with the training peptides.

**umami** (89 test peptides; 25% share a 5-mer with a training peptide)

| Model | Test subset | n | ACC | MCC | AUC |
|---|---|---|---|---|---|
| esm2_lit | all | 89 | 0.876 | 0.707 | 0.930 |
| esm2_lit | no shared 5-mer (grouped-split-like) | 67 | 0.851 | 0.692 | 0.923 |
| rf | all | 89 | 0.888 | 0.739 | 0.945 |
| rf | no shared 5-mer (grouped-split-like) | 67 | 0.866 | 0.723 | 0.928 |
| stack | all | 89 | 0.820 | 0.685 | 0.951 |
| stack | no shared 5-mer (grouped-split-like) | 67 | 0.806 | 0.675 | 0.933 |

**bitter** (128 test peptides; 34% share a 5-mer with a training peptide)

| Model | Test subset | n | ACC | MCC | AUC |
|---|---|---|---|---|---|
| esm2_lit | all | 128 | 0.836 | 0.676 | 0.948 |
| esm2_lit | shared a 5-mer with training | 44 | 0.886 | 0.780 | 0.979 |
| esm2_lit | no shared 5-mer (grouped-split-like) | 84 | 0.810 | 0.617 | 0.937 |
| rf | all | 128 | 0.891 | 0.782 | 0.965 |
| rf | shared a 5-mer with training | 44 | 0.932 | 0.872 | 0.992 |
| rf | no shared 5-mer (grouped-split-like) | 84 | 0.869 | 0.737 | 0.953 |
| stack | all | 128 | 0.906 | 0.812 | 0.973 |
| stack | shared a 5-mer with training | 44 | 0.955 | 0.912 | 0.992 |
| stack | no shared 5-mer (grouped-split-like) | 84 | 0.881 | 0.762 | 0.969 |
