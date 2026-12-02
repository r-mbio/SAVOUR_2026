**Table S14. Docking enrichment under four scoring functions**

| Receptor set | Scoring function | Binding energy AUC [95 % CI] | Ligand efficiency AUC | CNN affinity AUC | Length (control) AUC |
|---|---|---|---|---|---|
| CaSR, kokumi actives against random fragments | GNINA default | 0.60 [0.47, 0.72] | 0.56 [0.43, 0.68] | 0.52 [0.39, 0.65] | 0.50 [0.39, 0.62] |
| CaSR, kokumi actives against random fragments | Vina | 0.60 [0.47, 0.72] | 0.56 [0.43, 0.68] | 0.52 [0.39, 0.65] | 0.50 [0.39, 0.62] |
| CaSR, kokumi actives against random fragments | Vinardo | 0.58 [0.45, 0.70] | 0.55 [0.43, 0.68] | 0.55 [0.42, 0.68] | 0.50 [0.39, 0.62] |
| CaSR, kokumi actives against random fragments | AutoDock4 | 0.51 [0.39, 0.64] | 0.53 [0.40, 0.65] | 0.51 [0.38, 0.64] | 0.50 [0.39, 0.62] |
| T1R1/T1R3 template, umami actives against bitter peptides | GNINA default | 0.57 [0.44, 0.70] | 0.43 [0.31, 0.56] | 0.57 [0.44, 0.69] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against bitter peptides | Vina | 0.57 [0.44, 0.70] | 0.43 [0.31, 0.56] | 0.57 [0.44, 0.69] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against bitter peptides | Vinardo | 0.63 [0.51, 0.75] | 0.49 [0.37, 0.62] | 0.55 [0.42, 0.67] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against bitter peptides | AutoDock4 | 0.58 [0.46, 0.70] | 0.50 [0.37, 0.63] | 0.52 [0.39, 0.65] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against random fragments | GNINA default | 0.56 [0.43, 0.69] | 0.46 [0.34, 0.59] | 0.46 [0.33, 0.59] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against random fragments | Vina | 0.56 [0.42, 0.69] | 0.46 [0.33, 0.59] | 0.47 [0.35, 0.60] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against random fragments | Vinardo | 0.58 [0.44, 0.70] | 0.50 [0.37, 0.62] | 0.42 [0.30, 0.55] | 0.50 [0.38, 0.62] |
| T1R1/T1R3 template, umami actives against random fragments | AutoDock4 | 0.56 [0.44, 0.69] | 0.47 [0.34, 0.60] | 0.45 [0.33, 0.58] | 0.50 [0.38, 0.62] |
| TAS2R14, bitter actives against presumed non-bitter peptides | GNINA default | 0.57 [0.44, 0.69] | 0.56 [0.44, 0.69] | 0.53 [0.40, 0.66] | 0.50 [0.38, 0.62] |
| TAS2R14, bitter actives against presumed non-bitter peptides | Vina | 0.57 [0.44, 0.69] | 0.56 [0.44, 0.69] | 0.53 [0.40, 0.66] | 0.50 [0.38, 0.62] |
| TAS2R14, bitter actives against presumed non-bitter peptides | Vinardo | 0.48 [0.35, 0.61] | 0.54 [0.41, 0.67] | 0.61 [0.49, 0.73] | 0.50 [0.38, 0.62] |
| TAS2R14, bitter actives against presumed non-bitter peptides | AutoDock4 | 0.48 [0.35, 0.60] | 0.56 [0.43, 0.68] | 0.60 [0.47, 0.72] | 0.50 [0.38, 0.62] |

AUC for separating known actives from length-matched inactives (0.5 = no discrimination); 40 actives and 40 inactives per set, peptides of 2 to 5 residues, docked with GNINA into the template pockets under its default scoring function, Vina, Vinardo and AutoDock4. GNINA's default affinity is Vina's own function, so those two rows agree. The CNN affinity is added by GNINA's rescoring and is reported for each docking. This run sampled its peptides from the current training table, which has changed since the first enrichment run (Table 7), so 252 of the 320 peptides differ from those of Table 7; in both runs the intervals include 0.5.
