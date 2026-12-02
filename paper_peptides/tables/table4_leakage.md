**Table 4. Near-duplicate leakage in the official test sets**

| Task | Model | Test subset | n | ACC | MCC | AUC |
|---|---|---|---|---|---|---|
| umami | esm2_lit | all | 89 | 0.876 | 0.707 | 0.930 |
| umami | esm2_lit | no shared 5-mer (grouped-split-like) | 67 | 0.851 | 0.692 | 0.923 |
| umami | rf | all | 89 | 0.888 | 0.739 | 0.945 |
| umami | rf | no shared 5-mer (grouped-split-like) | 67 | 0.866 | 0.723 | 0.928 |
| umami | stack | all | 89 | 0.820 | 0.685 | 0.951 |
| umami | stack | no shared 5-mer (grouped-split-like) | 67 | 0.806 | 0.675 | 0.933 |
| bitter | esm2_lit | all | 128 | 0.836 | 0.676 | 0.948 |
| bitter | esm2_lit | shared a 5-mer with training | 44 | 0.886 | 0.780 | 0.979 |
| bitter | esm2_lit | no shared 5-mer (grouped-split-like) | 84 | 0.810 | 0.617 | 0.937 |
| bitter | rf | all | 128 | 0.891 | 0.782 | 0.965 |
| bitter | rf | shared a 5-mer with training | 44 | 0.932 | 0.872 | 0.992 |
| bitter | rf | no shared 5-mer (grouped-split-like) | 84 | 0.869 | 0.737 | 0.953 |
| bitter | stack | all | 128 | 0.906 | 0.812 | 0.973 |
| bitter | stack | shared a 5-mer with training | 44 | 0.955 | 0.912 | 0.992 |
| bitter | stack | no shared 5-mer (grouped-split-like) | 84 | 0.881 | 0.762 | 0.969 |

A test peptide counts as leaking if it shares a 5-mer with any training peptide. 'No shared 5-mer' approximates a similarity-grouped split.
