# Docking enrichment test

AUC of each docking component for separating known actives from length-matched inactives (95 % bootstrap CI). AUC 0.5 = no discrimination.

| Pocket | Actives vs | n (+/−) | GNINA affinity | structural (decoy-calibrated) | pharmacophore | final (pharmacophore + structural) | length (control) |
|---|---|---|---|---|---|---|---|
| casr (kokumi) | random | 40/40 | 0.53 [0.40–0.66] | 0.49 [0.36–0.62] | 0.72 [0.61–0.82] | 0.67 [0.56–0.78] | 0.50 [0.38–0.62] |
| t1r1_t1r3 (umami) | verified | 40/40 | 0.52 [0.39–0.64] | 0.50 [0.37–0.63] | 0.84 [0.75–0.91] | 0.78 [0.67–0.87] | 0.50 [0.39–0.62] |
| t1r1_t1r3 (umami) | random | 40/40 | 0.47 [0.35–0.60] | 0.48 [0.36–0.61] | 0.71 [0.60–0.80] | 0.65 [0.54–0.77] | 0.50 [0.38–0.62] |
| t2r (bitter) | verified | 40/40 | 0.49 [0.36–0.62] | 0.53 [0.40–0.65] | 0.57 [0.45–0.69] | 0.55 [0.42–0.67] | 0.50 [0.38–0.62] |