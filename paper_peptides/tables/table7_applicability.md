**Table 7. Applicability domain and split-conformal coverage**

| Task | ESM-2 layer | Distance threshold (cosine) | Test rows out of domain | Shortlisted out of domain | Coverage of test positives (nominal 0.9) | Coverage of test negatives | Shortlisted: confident positive |
|---|---|---|---|---|---|---|---|
| umami | 16 | 0.448 | 3.4 % | 4.5 % | 0.93 | 0.90 | 75.1 % |
| kokumi | 33 | 0.433 | 3.1 % | 1.4 % | 0.95 | 0.87 | 68.1 % |
| bitter | 22 | 0.440 | 3.9 % | 6.7 % | 0.94 | 0.87 | 0.6 % |

Out of domain: cosine distance to the 5 nearest training rows above the 95th percentile of the same distance over validation rows. 8.1 % of the 357 shortlisted peptides are out of domain for at least one task.
