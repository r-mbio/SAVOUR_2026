# Taste and oral receptors: registry, structural models, validation

All 53 human targets of taste and oral sensation are registered (`docs/RECEPTORS_TABLE.md`): umami (TAS1R1, TAS1R3, GRM1, GRM4), sweet (TAS1R2), kokumi (CASR, GPRC6A), **all 25 bitter receptors**, salty (four ENaC subunits), sour (OTOP1, PKD2L1, PKD1L3, ASIC1, ASIC3), fat (CD36, FFAR4, FFAR1), pungent and cooling (TRPV1, TRPA1, TRPM8) and six taste-signalling proteins. Accessions, experimental structures and AlphaFold models were **fetched** from UniProt, RCSB PDB and AlphaFold DB (`scripts/build_receptor_registry.py`), not typed.

## What the databases showed (and corrected)
- A **human sweet receptor** (TAS1R2/TAS1R3) now has experimental structures, including sucralose and advantame complexes: the earlier proxy (a medaka fish T1R2a/T1R3 domain, PDB 5X2M) is no longer the best template for sweet.
- **Only 5 of the 25 bitter receptors** have any experimental structure (TAS2R4, 14, 16, 43, 46); the other 20 are AlphaFold models.
- **Human TAS1R1 (umami) and OTOP1 have none.**
- ENaC, ASIC1a, FFAR4, FFAR1, TRPV1, TRPA1 and TRPM8 all have human structures.

## Tiers: how far to trust each model
| Tier | Meaning | Targets |
|---|---|---|
| T1 | pocket defined by a ligand in an experimental structure of the human receptor, on the extracellular (tastant) side | 13: TAS1R2, GRM1, GRM4, CASR, TAS2R14/16/43/46, FFAR4, FFAR1, TRPV1, TRPA1, TRPM8 |
| T2 | experimental structure, ligand outside the tastant site | none at present |
| T3 | AlphaFold model; site transferred from the most similar ligand-bound receptor (or, for CD36 only, a weak geometric candidate) | 25: TAS1R1, TAS1R3, GPRC6A, 21 bitter receptors, CD36 |
| T4 | no pocket to dock into: the tastant is an ion (Na+, H+) or the protein is downstream signalling | 15 |

Salt and sour are **not docking problems**: the tastant is the ion itself, passing a channel, so they are modelled by concentration, thresholds and sodium accounting (`modules/sensory`), and the channels are registered with their structures.

## How the pockets were built (`scripts/build_receptor_pockets.py`)
1. For each docking-capable target, scan its experimental entries for a drug-like ligand touching the target's own chain; the ligand centroid defines the pocket. For 7TM receptors with a bound G protein the **side of the receptor** is determined from the direction to the G protein, and **intracellular allosteric sites are rejected** (TAS2R14's first entries held only an intracellular ligand; the extracellular entry was found by scanning on). For class C receptors only **venus-flytrap-domain** ligands are accepted as tastant sites.
2. Everything else gets a site **transferred from the closest ligand-bound receptor** of the same family: sequence alignment, local superposition of the pocket-lining C-alpha atoms, then structure-based refinement (iterative closest-atom matching); the template with the highest pocket identity is used.
3. If no template exists (CD36), a LIGSITE-style **geometric candidate** is used, tagged weak.

Mistakes caught along the way and fixed: the tool named `prank` on this machine is a sequence aligner, not the P2Rank pocket predictor, so no P2Rank results were used; a first run overwrote the curated CaSR pocket (restored; new pockets live in an `rx_` namespace and a test guards the curated ones); TRPM8 first picked undecane as its "ligand" (now excluded); the first transfer used the wrong superposition direction.

## Validation
| Check | Result |
|---|---|
| **Pocket transfer, leave-one-out** (`results/validation/pocket_transfer/`) | bitter: 12 template-target pairs, median error 2.3 A, 100 % within 4 A; class C venus-flytrap: 12 pairs, median 2.0 A, 92 % within 4 A; best template per target: median 1.9 A, 100 % within 4 A (n = 8). Validates **site location** only, on 8 references. |
| **Geometric finder alone** | the true site is the top-1 pocket within 8 A for 23 % of 13 structures (31 % in the top 3): weak, used only for CD36 |
| **Redocking** (`results/validation/receptor_redocking/`) | the top-ranked pose is within 2 A of the real pose for 4 of 12 reference ligands (the closest of five poses for 7 of 12); median error 3.0 A. Good for the glutamate sites, TAS2R43 and FFAR4; poor for large flexible or glycosylated ligands and for tangeretin in TAS2R14 and TAS2R46 |
| **Known-ligand panel** (`results/receptor_panel/`) | 450 of 451 known-ligand dockings (35 control ligands into every receptor of their family) gave an in-pocket pose. For the 30 receptors with a known ligand, the mean AUC of docking CNN affinity for cognate against other ligands is **0.63** (median 0.65) against a permutation null of 0.50 (95th percentile 0.60; **p = 0.012**) and a ligand-size baseline of **0.55**. A real but modest signal; only 1-3 cognate ligands per receptor and the labels are incomplete (a ligand may also activate other receptors), so it is neither precise per receptor nor a prediction of activity. Per-receptor AUCs range from 0.08 (TAS2R31) to 1.00 (GRM4, TRPV1, TAS2R19). |

## What the models do and do not give you
- **Use:** to ask whether a candidate could fit a receptor's tastant pocket and which receptors to include in a wet-lab panel (bitter counter-screen, CaSR, T1R).
- **Do not use:** docking scores are size-dependent and are not affinities; scores must be compared with controls of the same receptor; T3 poses are hypotheses; the known-ligand panel shows modest enrichment across receptors but no score has been shown to predict activity for a new compound. **Receptor assays are the validation**, and `modules/sensory/receptor_to_threshold.py` turns them into taste thresholds once 6 or more compounds have both an EC50 and a panel threshold.

## Using it
```
python -I scripts/build_receptor_registry.py   # fetch accessions, structures, AlphaFold models
python -I scripts/build_receptor_pockets.py    # pockets and tiers
python -I scripts/build_receptor_ligands.py    # control and crystal ligands from PubChem and RCSB
python -I scripts/validate_pocket_transfer.py; python scripts/validate_receptor_docking.py; python scripts/run_receptor_panel.py
python -I scripts/make_receptor_table.py       # docs/RECEPTORS_TABLE.md
```
API: `GET /api/receptors/targets`, `/targets/{gene}`, `/summary`, `/validation`; `POST /api/receptors/dock` (SMILES or a peptide against up to six receptors; T4 targets are refused).
