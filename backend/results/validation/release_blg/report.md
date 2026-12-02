# Release model vs a real tryptic digest of bovine beta-lactoglobulin

137 unique peptides identified by LC-MS/MS in a 60 min trypsin hydrolysate (DH 11.97 %); 137 within 4-40 residues; 5809 candidate substrings. AUC = chance an observed peptide outranks an unobserved one of the same length (0.5 = no skill).

| predictor | AUC | observed peptides with predicted amount > 0 | median percentile of observed (among predicted, same length) |
|---|---|---|---|
| release model with AlphaFold accessibility (native) | 0.767 | 137 | 0.87 |
| release model, structure ignored | 0.852 | 137 | 0.9 |
| release model with AlphaFold accessibility, 50 % denatured | 0.855 | 137 | 0.91 |
| trivial rule: both ends at a trypsin site | 0.604 |  |  |
| trivial rule: longer peptide wins | 0.500 |  |  |

Limits: presence only, no intensities, so amounts are not validated; one protein, one enzyme, one DH; unobserved candidates include peptides LC-MS cannot detect; the observed list contains non-tryptic ends (e.g. after Gly) that the trypsin rules treat only through a background rate. This is the first comparison with a real digest and replaces the six-peptide soy retrodiction as the main evidence for the release model, with the same caveats.
