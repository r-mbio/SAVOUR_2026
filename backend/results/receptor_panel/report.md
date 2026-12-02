# Receptor panel: known ligands docked into every receptor of their family

450 of 451 dockings produced an in-pocket pose. Cognate-vs-other AUC (CNN affinity) for 30 receptors with known ligands: median 0.65; above 0.5 for 67%; above 0.7 for 43%.

| receptor | tier | cognate ligands | other ligands | AUC |
|---|---|---|---|---|
| TAS1R1 | T3 | 2 | 9 | 0.58 |
| TAS1R2 | T1 | 2 | 9 | 0.89 |
| TAS1R3 | T3 | 1 | 10 | 0.70 |
| GRM1 | T1 | 1 | 10 | 0.85 |
| GRM4 | T1 | 1 | 10 | 1.00 |
| CASR | T1 | 3 | 8 | 0.62 |
| GPRC6A | T3 | 2 | 9 | 0.61 |
| TAS2R1 | T3 | 1 | 13 | 0.54 |
| TAS2R4 | T3 | 1 | 13 | 0.77 |
| TAS2R5 | T3 | 1 | 13 | 0.77 |
| TAS2R7 | T3 | 1 | 13 | 0.92 |
| TAS2R8 | T3 | 1 | 13 | 0.77 |
| TAS2R9 | T3 | 1 | 13 | 0.54 |
| TAS2R10 | T3 | 1 | 12 | 0.92 |
| TAS2R13 | T3 | 1 | 13 | 0.85 |
| TAS2R14 | T1 | 1 | 13 | 0.46 |
| TAS2R16 | T1 | 1 | 13 | 0.38 |
| TAS2R19 | T3 | 1 | 13 | 1.00 |
| TAS2R31 | T3 | 1 | 13 | 0.08 |
| TAS2R38 | T3 | 2 | 12 | 0.25 |
| TAS2R39 | T3 | 1 | 13 | 0.46 |
| TAS2R40 | T3 | 1 | 13 | 0.15 |
| TAS2R43 | T1 | 1 | 13 | 0.77 |
| TAS2R46 | T1 | 1 | 13 | 0.92 |
| CD36 | T3 | 1 | 4 | 0.50 |
| FFAR4 | T1 | 2 | 3 | 0.50 |
| FFAR1 | T1 | 2 | 3 | 0.67 |
| TRPV1 | T1 | 1 | 2 | 1.00 |
| TRPA1 | T1 | 1 | 2 | 0.00 |
| TRPM8 | T1 | 1 | 2 | 0.50 |

Low power by design: one to three cognate ligands per receptor, promiscuous bitter receptors, docking scores that scale with ligand size. An AUC near 0.5 means docking does not separate cognate from other ligands here; that is the honest reading, and it is why receptor assays are the validation, not docking.

## Controls

- Permutation null (cognate labels shuffled within each receptor): mean AUC 0.50, 95th percentile 0.60; observed mean 0.63, permutation p = 0.011.
- Ligand-size baseline (heavy-atom count alone as the score): mean AUC 0.55, median 0.58, against 0.63 / 0.65 for the docking CNN affinity.
- Reading: docking separates cognate ligands from other ligands better than chance and better than ligand size alone.
