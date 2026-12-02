# Can structure predict meaty and brothy odour? A computational check on public odour data

**Research use only. Leffingwell and Arctander are CC-BY-NC; Good Scents is a scraped dump. No data or model is stored in the repository.**

Label `meat_like`: Leffingwell = meaty OR beefy OR brothy OR chicken; Good Scents = a descriptor matching `\b(meaty|beefy|brothy|bouillon|beef|pork|gravy|meat)\b|\bchicken\b(?! coup)`. Training: Leffingwell (3,400 compounds after de-duplication). External test: Good Scents compounds not in Leffingwell (4,077 compounds, 2,354 overlapping ones removed).

| test and model | compounds | meat-like | AUC (95 % CI) | average precision (95 % CI) |
|---|---|---|---|---|
| internal, similarity-clustered 5-fold CV: fingerprint model | 3,400 | 235 (6.9%) | 0.942 (0.929 to 0.955) | 0.519 (0.458 to 0.590) |
| internal CV: 'contains sulfur' | 3,400 | 235 (6.9%) | 0.878 (0.857 to 0.900) | 0.332 (0.294 to 0.372) |
| external: fingerprint model | 1,723 | 33 (1.9%) | 0.898 (0.839 to 0.950) | 0.206 (0.123 to 0.348) |
| external: 'contains sulfur' | 1,723 | 33 (1.9%) | 0.832 (0.757 to 0.906) | 0.109 (0.062 to 0.164) |
| external, dissimilar (Tanimoto < 0.5): fingerprint model | 785 | 17 (2.2%) | 0.875 (0.753 to 0.958) | 0.235 (0.095 to 0.436) |
| external, dissimilar: 'contains sulfur' | 785 | 17 (2.2%) | 0.801 (0.684 to 0.909) | 0.098 (0.040 to 0.172) |

Key odorants (score of the model that did not see the compound; rank among all Leffingwell out-of-fold scores):

| compound | score | percentile | Leffingwell label |
|---|---|---|---|
| 2-methyl-3-furanthiol | 0.562 | 0.97 | 1 |
| 2-furfurylthiol | 0.628 | 0.99 | 0 |
| methional | 0.298 | 0.91 | 1 |
| bis(2-methyl-3-furyl) disulfide | 0.744 | 1.00 | 1 |
| 12-methyltridecanal | 0.050 | 0.75 | 1 |
| hexanal (lipid off-note, expected NOT meaty) | 0.018 | 0.57 | 0 |
| vanillin (expected NOT meaty) | 0.004 | 0.25 | 0 |

What this supports: structure separates meat-like odorants from other compounds well (AUC about 0.9 on an independent compilation), and the sulfur-containing heterocycles and thiols that drive meat aroma score high. What it does not: a simple 'contains sulfur' rule already reaches AUC 0.83 externally, and the fingerprint model's advantage over it is clear internally but its intervals overlap externally (17 to 33 positives). Precision is low (average precision 0.21 at 1.9 % prevalence), so it ranks, it does not decide. The model misses fat-derived meaty notes (12-methyltridecanal scores at the 75th percentile). Labels are perfumery and flavour descriptors, not a controlled panel. It classifies small volatile molecules; it does not predict peptides, and it does not predict which compounds form from a food.
