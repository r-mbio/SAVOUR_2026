# Docking enrichment under four scoring functions

AUC [95 % CI] for separating known actives from length-matched inactives (0.5 = no discrimination).

## casr|kokumi|random

| scoring | binding energy | ligand efficiency | CNN affinity | length (control) |
|---|---|---|---|---|
| GNINA default | 0.60 [0.47, 0.72] | 0.56 [0.43, 0.68] | 0.52 [0.39, 0.65] | 0.50 [0.39, 0.62] |
| Vina | 0.60 [0.47, 0.72] | 0.56 [0.43, 0.68] | 0.52 [0.39, 0.65] | 0.50 [0.39, 0.62] |
| Vinardo | 0.58 [0.45, 0.70] | 0.55 [0.43, 0.68] | 0.55 [0.42, 0.68] | 0.50 [0.39, 0.62] |
| AutoDock4 | 0.51 [0.39, 0.64] | 0.53 [0.40, 0.65] | 0.51 [0.38, 0.64] | 0.50 [0.39, 0.62] |

## t1r1_t1r3|umami|verified

| scoring | binding energy | ligand efficiency | CNN affinity | length (control) |
|---|---|---|---|---|
| GNINA default | 0.57 [0.44, 0.70] | 0.43 [0.31, 0.56] | 0.57 [0.44, 0.69] | 0.50 [0.38, 0.62] |
| Vina | 0.57 [0.44, 0.70] | 0.43 [0.31, 0.56] | 0.57 [0.44, 0.69] | 0.50 [0.38, 0.62] |
| Vinardo | 0.63 [0.51, 0.75] | 0.49 [0.37, 0.62] | 0.55 [0.42, 0.67] | 0.50 [0.38, 0.62] |
| AutoDock4 | 0.58 [0.46, 0.70] | 0.50 [0.37, 0.63] | 0.52 [0.39, 0.65] | 0.50 [0.38, 0.62] |

## t1r1_t1r3|umami|random

| scoring | binding energy | ligand efficiency | CNN affinity | length (control) |
|---|---|---|---|---|
| GNINA default | 0.56 [0.43, 0.69] | 0.46 [0.34, 0.59] | 0.46 [0.33, 0.59] | 0.50 [0.38, 0.62] |
| Vina | 0.56 [0.42, 0.69] | 0.46 [0.33, 0.59] | 0.47 [0.35, 0.60] | 0.50 [0.38, 0.62] |
| Vinardo | 0.58 [0.44, 0.70] | 0.50 [0.37, 0.62] | 0.42 [0.30, 0.55] | 0.50 [0.38, 0.62] |
| AutoDock4 | 0.56 [0.44, 0.69] | 0.47 [0.34, 0.60] | 0.45 [0.33, 0.58] | 0.50 [0.38, 0.62] |

## t2r|bitter|verified

| scoring | binding energy | ligand efficiency | CNN affinity | length (control) |
|---|---|---|---|---|
| GNINA default | 0.57 [0.44, 0.69] | 0.56 [0.44, 0.69] | 0.53 [0.40, 0.66] | 0.50 [0.38, 0.62] |
| Vina | 0.57 [0.44, 0.69] | 0.56 [0.44, 0.69] | 0.53 [0.40, 0.66] | 0.50 [0.38, 0.62] |
| Vinardo | 0.48 [0.35, 0.61] | 0.54 [0.41, 0.67] | 0.61 [0.49, 0.73] | 0.50 [0.38, 0.62] |
| AutoDock4 | 0.48 [0.35, 0.60] | 0.56 [0.43, 0.68] | 0.60 [0.47, 0.72] | 0.50 [0.38, 0.62] |
