# Kokumi / CaSR docking test against published receptor data (protocol, written before any docking)

Question: does GNINA docking of gamma-glutamyl peptides into the pipeline's CaSR pocket rank them by their measured human CaSR activity?

Data: Ohsu et al. 2010, J Biol Chem 285:1016-1022, Table 1 (Xenopus oocytes expressing human CaSR; "CaSR activity" = lowest peptide concentration, in uM,
at which a current was detected; lower = more potent). Values were read by a subagent from the open-access page; not yet checked against the PDF.
Included: peptides whose residues are all among the 20 standard amino acids (gamma-Glu-X or gamma-Glu-X-Y). Excluded: non-standard residues (Met(O),
Tau, Orn, Cys(S-Me), Cys(S-Me)(O), Cys(S-allyl), Cys(SNO), tert-Leu, Abu), amides and alcohols, and the first entry of gamma-Glu-Cys-Gly (30 uM; the
paper lists it twice, 30 and 3 uM; the 3 uM entry, marked GSH, is kept). 32 peptides.

Ligands: built from SMILES with the gamma (side-chain) peptide bond, L-amino acids, neutral form, RDKit ETKDGv3 seed 42, MMFF; same GNINA settings,
pocket (casr), scoring (default) and seed as the pipeline. Best-pose GNINA affinity (kcal/mol) is the docking score.

Endpoints, fixed in advance (no change after seeing results):
 1. Primary: Spearman rho between (-GNINA affinity) and pActivity = -log10(uM), with a 95% bootstrap CI (2000 resamples). Docking "tracks activity" only
    if the CI excludes 0 in the positive direction.
 2. Size control: partial Spearman after removing heavy-atom count, and the heavy-atom count alone as a predictor. Potent peptides (GSH, gamma-Glu-Val-Gly)
    are small, so a result that disappears after size control is not evidence for docking.
 3. Secondary: AUC for potent (<= 10 uM) vs weak (>= 300 uM) peptides.
Interpretation: a positive result supports using docking as a coarse CaSR filter for gamma-glutamyl peptides only. A null result is reported as no evidence.
Limits: n = 32, one peptide family (gamma-Glu), one receptor, oocyte data, CaSR pocket assumed to be the pipeline's site (PDB 5K5S template).
