**Table S19. Structure and release checks against known answers**

| Check | Result |
|---|---|
| Redocking of each reference ligand into its own pocket | top-ranked pose within 2 Å for 4 of 12; closest pose within 2 Å for 7; median top-1 RMSD 3.0 Å |
| Pocket transfer, leave-one-out: bitter | 12 template-target pairs; median error 2.3 Å; 100 % within 4 Å |
| Pocket transfer, leave-one-out: classC_VFT | 12 template-target pairs; median error 2.0 Å; 92 % within 4 Å |
| Geometric pocket finder (no template) | top-1 within 8 Å of the true site for 3 of 13 structures; one of the top 3 for 4 of 13 |
| Digest of bovine β-lactoglobulin: release model with AlphaFold accessibility (native) | AUC 0.767 |
| Digest of bovine β-lactoglobulin: release model, structure ignored | AUC 0.852 |
| Digest of bovine β-lactoglobulin: release model with AlphaFold accessibility, 50 % denatured | AUC 0.855 |
| Digest of bovine β-lactoglobulin: trivial rule: both ends at a trypsin site | AUC 0.604 |
| Digest of bovine β-lactoglobulin: trivial rule: longer peptide wins | AUC 0.500 |

Digest check: 137 peptides identified by LC-MS/MS in a 60 min trypsin hydrolysate (degree of hydrolysis 12.0 %) against 5809 candidate substrings; AUC is the chance that an observed peptide outranks an unobserved one of the same length (0.5 = no skill). Presence only, no intensities; one protein, one enzyme, one degree of hydrolysis.
