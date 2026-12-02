**Table S20. Can molecular structure predict a meat-like odour? Public odour data, small volatile molecules**

| Test | Model | Compounds | Meat-like | AUC [95 % CI] | Average precision [95 % CI] |
|---|---|---|---|---|---|
| Internal, similarity-clustered 5-fold CV | fingerprint random forest | 3,400 | 235 (6.9 %) | 0.942 [0.929–0.955] | 0.519 [0.458–0.590] |
| Internal, similarity-clustered 5-fold CV | 'contains sulfur' rule | 3,400 | 235 (6.9 %) | 0.878 [0.857–0.900] | 0.332 [0.294–0.372] |
| External (Good Scents compounds not in training) | fingerprint random forest | 1,723 | 33 (1.9 %) | 0.898 [0.839–0.950] | 0.206 [0.123–0.348] |
| External (Good Scents compounds not in training) | 'contains sulfur' rule | 1,723 | 33 (1.9 %) | 0.832 [0.757–0.906] | 0.109 [0.062–0.164] |
| External, dissimilar (Tanimoto < 0.5) | fingerprint random forest | 785 | 17 (2.2 %) | 0.875 [0.753–0.958] | 0.235 [0.095–0.436] |
| External, dissimilar (Tanimoto < 0.5) | 'contains sulfur' rule | 785 | 17 (2.2 %) | 0.801 [0.684–0.909] | 0.098 [0.040–0.172] |

Label meat_like: Leffingwell = meaty OR beefy OR brothy OR chicken; Good Scents = a descriptor pattern. Research use only: Leffingwell and Arctander are CC-BY-NC and Good Scents is a scraped dump; no data or model is stored in the repository. These are odorants, not peptides.
