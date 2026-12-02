**Table 1. Held-out test split of the internal benchmark**

| Task | Test positives | Random-fragment negatives | Benchmark negatives | ESM-2 layer used |
|---|---|---|---|---|
| kokumi | 38 | 510 | 0 | 33 |
| umami | 139 | 510 | 125 | 16 |
| bitter | 200 | 510 | 107 | 22 |
| sweet | 30 | 510 | 0 | 22 |

Similarity-grouped split of 5100 rows: 3404 train, 766 validation, 930 test. Benchmark negatives are peptides reported as not having the taste (only umami and bitter have them).
