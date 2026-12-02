# Receptor targets and our structural model of each

Generated from `backend/data/receptors/registry.json` (UniProt, RCSB PDB and AlphaFold DB, retrieved 2026-10-31) and `backend/data/receptors/pockets/tiers.json`. 53 human targets.

Tiers: **T1** pocket defined by a ligand in an experimental structure of the human receptor; **T2** experimental structure, ligand outside the tastant site; **T3** AlphaFold model with a site transferred from a ligand-bound homologue (leave-one-out validated) or a geometric candidate (weak); **T4** no pocket to dock into (the tastant is an ion, or the protein is downstream signalling).

| taste | gene | UniProt | experimental structures | model structure | tier | pocket | template identity | controls |
|---|---|---|---|---|---|---|---|---|
| umami | GRM1 | Q13255 | 8 | experimental 9WQO | T1 | GGL |  | glutamic acid |
| umami | GRM4 | Q14833 | 8 | experimental 8JD4 | T1 | GLU |  | L-AP4 |
| umami | TAS1R1 | Q7RTX1 | 0 | alphafold AF-Q7RTX1-F1 | T3 | site transferred from TAS1R2 | 40% from TAS1R2 | L-glutamic acid, inosine monophosphate |
| umami | TAS1R3 | Q7RTX0 | 16 | alphafold AF-Q7RTX0-F1 | T3 | site transferred from TAS1R2 | 36% from TAS1R2 | sucralose |
| sweet | TAS1R2 | Q8TE23 | 25 | experimental 9OQ3 | T1 | A1CD7 |  | sucralose, aspartame |
| kokumi | CASR | P41180 | 31 | experimental 5FBK | T1 | TCR |  | cinacalcet, L-tryptophan, L-phenylalanine |
| kokumi | GPRC6A | Q5T6X5 | 0 | alphafold AF-Q5T6X5-F1 | T3 | site transferred from TAS1R2 | 33% from TAS1R2 | L-ornithine, L-arginine |
| bitter | TAS2R1 | Q9NYW7 | 0 | alphafold AF-Q9NYW7-F1 | T3 | site transferred from TAS2R46 | 37% from TAS2R46 | picrotoxinin |
| bitter | TAS2R10 | Q9NYW0 | 0 | alphafold AF-Q9NYW0-F1 | T3 | site transferred from TAS2R14 | 45% from TAS2R14 | strychnine |
| bitter | TAS2R13 | Q9NYV9 | 0 | alphafold AF-Q9NYV9-F1 | T3 | site transferred from TAS2R14 | 53% from TAS2R14 | denatonium benzoate |
| bitter | TAS2R14 | Q9NYV8 | 17 | experimental 9W0Q | T1 | A1EUI |  | flufenamic acid |
| bitter | TAS2R16 | Q9NYV7 | 4 | experimental 9K6L | T1 | SA0 |  | salicin |
| bitter | TAS2R19 | P59542 | 0 | alphafold AF-P59542-F1 | T3 | site transferred from TAS2R46 | 71% from TAS2R46 | quinine |
| bitter | TAS2R20 | P59543 | 0 | alphafold AF-P59543-F1 | T3 | site transferred from TAS2R46 | 73% from TAS2R46 |  |
| bitter | TAS2R3 | Q9NYW6 | 0 | alphafold AF-Q9NYW6-F1 | T3 | site transferred from TAS2R46 | 40% from TAS2R46 |  |
| bitter | TAS2R30 | P59541 | 0 | alphafold AF-P59541-F1 | T3 | site transferred from TAS2R46 | 88% from TAS2R46 |  |
| bitter | TAS2R31 | P59538 | 0 | alphafold AF-P59538-F1 | T3 | site transferred from TAS2R43 | 90% from TAS2R43 | saccharin |
| bitter | TAS2R38 | P59533 | 0 | alphafold AF-P59533-F1 | T3 | site transferred from TAS2R14 | 33% from TAS2R14 | phenylthiocarbamide, propylthiouracil |
| bitter | TAS2R39 | P59534 | 0 | alphafold AF-P59534-F1 | T3 | site transferred from TAS2R14 | 34% from TAS2R14 | epicatechin |
| bitter | TAS2R4 | Q9NYW5 | 2 | alphafold AF-Q9NYW5-F1 | T3 | site transferred from TAS2R14 | 31% from TAS2R14 | quinine |
| bitter | TAS2R40 | P59535 | 0 | alphafold AF-P59535-F1 | T3 | site transferred from TAS2R14 | 33% from TAS2R14 | sodium benzoate |
| bitter | TAS2R41 | P59536 | 0 | alphafold AF-P59536-F1 | T3 | site transferred from TAS2R16 | 38% from TAS2R16 |  |
| bitter | TAS2R42 | Q7RTR8 | 0 | alphafold AF-Q7RTR8-F1 | T3 | site transferred from TAS2R14 | 42% from TAS2R14 |  |
| bitter | TAS2R43 | P59537 | 2 | experimental 9OXA | T1 | GOQ |  | aristolochic acid |
| bitter | TAS2R45 | P59539 | 0 | alphafold AF-P59539-F1 | T3 | site transferred from TAS2R43 | 86% from TAS2R43 |  |
| bitter | TAS2R46 | P59540 | 8 | experimental 9W0U | T1 | A1EUI |  | strychnine |
| bitter | TAS2R5 | Q9NYW4 | 0 | alphafold AF-Q9NYW4-F1 | T3 | site transferred from TAS2R46 | 34% from TAS2R46 | cycloheximide |
| bitter | TAS2R50 | P59544 | 0 | alphafold AF-P59544-F1 | T3 | site transferred from TAS2R46 | 71% from TAS2R46 |  |
| bitter | TAS2R60 | P59551 | 0 | alphafold AF-P59551-F1 | T3 | site transferred from TAS2R16 | 34% from TAS2R16 |  |
| bitter | TAS2R7 | Q9NYW3 | 0 | alphafold AF-Q9NYW3-F1 | T3 | site transferred from TAS2R14 | 44% from TAS2R14 | quinine |
| bitter | TAS2R8 | Q9NYW2 | 0 | alphafold AF-Q9NYW2-F1 | T3 | site transferred from TAS2R46 | 40% from TAS2R46 | denatonium benzoate |
| bitter | TAS2R9 | Q9NYW1 | 0 | alphafold AF-Q9NYW1-F1 | T3 | site transferred from TAS2R46 | 42% from TAS2R46 | ofloxacin |
| salty | SCNN1A | P37088 | 3 | experimental 6WTH | T4 |  |  | amiloride |
| salty | SCNN1B | P51168 | 5 | experimental 6WTH | T4 |  |  |  |
| salty | SCNN1D | P51172 | 1 | experimental 9BLR | T4 |  |  |  |
| salty | SCNN1G | P51170 | 5 | experimental 6WTH | T4 |  |  |  |
| sour | ACCN2 | P78348 | 16 | experimental 9E4I | T4 |  |  |  |
| sour | ACCN3 | Q9UHC3 | 0 | alphafold AF-Q9UHC3-F1 | T4 |  |  |  |
| sour | OTOP1 | Q7RTM1 | 0 | alphafold AF-Q7RTM1-F1 | T4 |  |  | zinc |
| sour | PKD1L3 | Q7Z443 | 0 | alphafold AF-Q7Z443-F1 | T4 |  |  |  |
| sour | PKD2L1 | Q9P0L9 | 3 | experimental 3TE3 | T4 |  |  |  |
| fat | CD36 | P16671 | 1 | alphafold AF-P16671-F1 | T3 | geometric candidate site |  | oleic acid |
| fat | FFAR1 | O14842 | 9 | experimental 8EIT | T1 | HXA |  | TAK-875, linoleic acid |
| fat | FFAR4 | Q5NUL3 | 16 | experimental 8G59 | T1 | YN9 |  | TUG-891, alpha-linolenic acid |
| pungent | TRPA1 | O75762 | 18 | experimental 9VU1 | T1 | A1ETS |  | allyl isothiocyanate |
| pungent | TRPV1 | Q8NER1 | 16 | experimental 11CL | T1 | A1C8J |  | capsaicin |
| cooling | TRPM8 | Q7Z2W7 | 6 | experimental 9PB5 | T1 | XUQ |  | menthol |
| signalling | CALHM1 | Q8IU99 | 4 | experimental 8GMP | T4 |  |  |  |
| signalling | CALHM3 | Q86XJ0 | 0 | alphafold AF-Q86XJ0-F1 | T4 |  |  |  |
| signalling | GNAT3 | A8MTJ3 | 7 | experimental 8VY9 | T4 |  |  |  |
| signalling | ITPR3 | Q14573 | 24 | experimental 8TKG | T4 |  |  |  |
| signalling | PLCB2 | Q00722 | 2 | experimental 2ZKM | T4 |  |  |  |
| signalling | TRPM5 | Q9NZQ8 | 0 | alphafold AF-Q9NZQ8-F1 | T4 |  |  |  |

Counts by tier: T1 13, T3 25, T4 15.
