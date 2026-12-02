# Redocking of each reference ligand into its own pocket

Top-ranked pose within 2 A of the real pose: 4 of 12 (closest of all poses: 7). Median top-1 RMSD 3.0 A.

| receptor | structure | ligand | heavy atoms | score (kcal/mol) | CNN pose score | top-1 RMSD (A) | best-pose RMSD (A) |
|---|---|---|---|---|---|---|---|
| TAS1R2 | 9OQ3 | advantame | 33 | -8.8 | 0.58 | 5.8 | 1.4 |
| GRM1 | 9WQO | GAMMA-L-GLUTAMIC ACID | 10 | -6.7 | 0.76 | 1.2 | 1.2 |
| GRM4 | 8JD4 | GLUTAMIC ACID | 10 | -6.5 | 0.98 | 0.6 | 0.6 |
| CASR | 5FBK | CYCLOMETHYLTRYPTOPHAN | 16 | -8.5 | 0.80 | 2.7 | 0.4 |
| TAS2R14 | 9W0Q | 5,6,7,8-tetramethoxy-2-(4-methoxypheny | 27 | -7.4 | 0.55 | 7.8 | 3.5 |
| TAS2R16 | 9K6L | 2-(hydroxymethyl)phenyl beta-D-glucopy | 20 | -7.7 | 0.91 | 2.4 | 1.1 |
| TAS2R43 | 9OXA | 8-methoxy-6-nitro-naphtho[1,2-e][1,3]b | 25 | -12.4 | 0.93 | 0.5 | 0.5 |
| TAS2R46 | 9W0U | 5,6,7,8-tetramethoxy-2-(4-methoxypheny | 27 | -7.4 | 0.44 | 8.1 | 3.6 |
| FFAR4 | 8G59 | 3-{4-[(4-fluoro-4'-methyl[1,1'-bipheny | 27 | -12.4 | 0.97 | 0.9 | 0.9 |
| FFAR1 |  | HXA | | | | | reference pose could not be rebuilt (missing atoms or bond-order assignment failed) |
| TRPV1 | 11CL | (2E)-N-{(1R)-1-[3,5-difluoro-4-(methan | 33 | -9.8 | 0.67 | 3.2 | 3.1 |
| TRPA1 | 9VU1 | Liquiritin apioside | 39 | -8.9 | 0.39 | 9.6 | 8.2 |
| TRPM8 | 9PB5 | (1R,2S,5R)-5-methyl-2-(propan-2-yl)cyc | 11 | -6.6 | 0.73 | 4.6 | 2.0 |

Redocking tests whether the pocket and the docking setup can reproduce a known pose; it does not show that the docking score predicts activity for new ligands. Flexible ligands (long lipids, glycosides) are expected to do worse.
