# Figures, tables and manuscript: what is in place and what each was built from

Built by `python paper_peptides/build_all.py`. The hash is the first 12 characters of the SHA-256 of the source file when the item was built; `tests/test_paper_peptides_build.py` fails if a source has changed since.

| item | files | status | built from (file and hash) |
|---|---|---|---|
| Figure 1. SAVOUR, an AI pipeline from food protein to ranked taste peptides, with the tests behind each stage. | fig1_pipeline.png, fig1_pipeline.pdf | in place |  |
| Figure 2. On a similarity-grouped split the SAVOUR model is not distinguishable from the best simple baseline, and removing the random-fragment negatives lowers its AUC. | fig2_internal_benchmark.png, fig2_internal_benchmark.pdf | in place | benchmark.json 9c4a19dbeb26 |
| Figure 3. On the official benchmark files the SAVOUR fused model scores above the published figures, with overlapping intervals. | fig3_official_splits.png, fig3_official_splits.pdf | in place | official.json 398e0ffb2b36; official_fusion.json 430b3e09bcd1 |
| Figure 4. Near-duplicate leakage in the official test sets inflates AUC. | fig4_leakage.png, fig4_leakage.pdf | in place | official_leakage.json 59f5f7aa035a |
| Figure 5. Scores should be read as rankings: calibration is imperfect, prediction-set coverage is near the nominal level, and shortlisted peptides score high for kokumi and umami and low for bitter. | fig5_calibration_applicability.png, fig5_calibration_applicability.pdf | in place | benchmark.json 9c4a19dbeb26; applicability_summary.json 30dba5e4e4ef; applicability_domain.csv b9fa4387cbcf |
| Figure 6. About half of the shortlisted peptides are novel within chance; the rest are exact matches, variants or scrambles of known peptides. | fig6_novelty.png, fig6_novelty.pdf | in place | novelty_summary.json b7e51dd23cd2; novelty_per_peptide.csv 166f2786b035 |
| Figure 7. Applied to soy, pea, wheat and rice protein sets, SAVOUR returns a short list of low-bitterness, high-umami and high-kokumi peptides and ranks enzyme sets for releasing them. | fig7_seed_application.png, fig7_seed_application.pdf | in place | summary.csv 7a8eba02c260; validation_trio_seed.csv d33440eea623; discovery_report_peptides.csv f1e47b1a35d6; discovery_report_peptides.csv 7fa807f99e79; discovery_report_peptides.csv 337baaa5d7ee; discovery_report_peptides.csv 9e378572e2db |
| Figure S2. Receptor modelling places some known ligands correctly, but docking affinity showed no discrimination of taste-active peptides or of CaSR potency. | figS2_receptor_evidence.png, figS2_receptor_evidence.pdf | in place | docking_enrichment.json 114bd38bc15e; result.json f7e12c95acfe; result.json a090484c6881; docking_enrichment.csv ab831e8ca4d0; comparison.json 61c93af5ab02; docking.json 8eb0ec962851 |
| Figure S3. The release model reproduces a real digest only when structure is ignored, and structure predicts meat-like odour for small molecules. | figS3_digest_and_odorants.png, figS3_digest_and_odorants.pdf | in place | result.json 43f6f471402a; aroma_meaty_validation.json 4123cb2a825e |
| Table 1. Held-out test split | table1_data_and_split.csv, table1_data_and_split.md | in place | benchmark.json 9c4a19dbeb26 |
| Table 2. Internal benchmark: AUC against random fragments | table2_internal_benchmark.csv, table2_internal_benchmark.md | in place | benchmark.json 9c4a19dbeb26 |
| Table 3. Official benchmark splits | table3_official_splits.csv, table3_official_splits.md | in place | official.json 398e0ffb2b36; official_fusion.json 430b3e09bcd1 |
| Table 4. Near-duplicate leakage | table4_leakage.csv, table4_leakage.md | in place | official_leakage.json 59f5f7aa035a |
| Table 5. Chemical representation | table5_chemistry_representation.csv, table5_chemistry_representation.md | in place | smiles_experiment.json 33e9022345a5 |
| Table 6. Toxicity against the ToxinPred 3.0 method | table6_toxicity.csv, table6_toxicity.md | in place | toxicity_reference.json f8a10a93fa9f |
| Table S18. Docking enrichment | tableS18_docking_enrichment.csv, tableS18_docking_enrichment.md | in place | docking_enrichment.json 114bd38bc15e |
| Table S19. Structure and release checks | tableS19_structure_validation.csv, tableS19_structure_validation.md | in place | result.json f7e12c95acfe; result.json a090484c6881; result.json 43f6f471402a |
| Table S20. Odorant validation | tableS20_odorant_validation.csv, tableS20_odorant_validation.md | in place | aroma_meaty_validation.json 4123cb2a825e |
| Table 7. Applicability domain and conformal coverage | table7_applicability.csv, table7_applicability.md | in place | applicability_summary.json 30dba5e4e4ef |
| Table 8. Novelty against chance | table8_novelty.csv, table8_novelty.md | in place | novelty_summary.json b7e51dd23cd2 |
| Table 9. Whole-seed simulation | table9_seed_core.csv, table9_seed_core.md | in place | summary.csv 7a8eba02c260 |
| Table S21. High-ranked and low-ranked example peptides | tableS21_picks.csv, tableS21_picks.md | in place | validation_trio_seed.csv d33440eea623 |
| Table S1. Internal benchmark in full | tableS1_internal_benchmark_full.csv, tableS1_internal_benchmark_full.md | in place | benchmark.json 9c4a19dbeb26 |
| Table S2. Sequence and chemistry fusion on the official files | tableS2_fusion_official.csv, tableS2_fusion_official.md | in place | official_fusion.json 430b3e09bcd1 |
| Table S3. Language-model ensemble, internal split | tableS3_language_model_ensemble.csv, tableS3_language_model_ensemble.md | in place | v3_experiment.json 8f21b5b3586d |
| Table S3b. Language-model ensemble, official files | tableS3b_language_model_ensemble_official.csv, tableS3b_language_model_ensemble_official.md | in place | v3_experiment.json 8f21b5b3586d |
| Table S4. Key odorants | tableS4_key_odorants.csv, tableS4_key_odorants.md | in place | aroma_meaty_validation.json 4123cb2a825e |
| Table S5. KokumiPD graph network on our kokumi split | tableS5_kokumipd.csv, tableS5_kokumipd.md | in place | kokumipd_gnn_scores.csv d54f95cccf69 |
| Table S6. ESM ablations: size, layer, pooling, head, features | tableS6_esm_ablation.csv, tableS6_esm_ablation.md | in place | esm_ablation.json 788974c9e226 |
| Table S7. Neural networks trained from scratch | tableS7_neural_baselines.csv, tableS7_neural_baselines.md | in place | neural_baselines.json d4af41f64449 |
| Table S8. Newer published predictors on the official files | tableS8_published_predictors.csv, tableS8_published_predictors.md | in place | published_predictors.json 5405f75a0399 |
| Table S9. BTP640: matched threshold and tuned models | tableS9_matched_threshold.csv, tableS9_matched_threshold.md | in place | official_matched.json 11fb51a8853b |
| Table S10. Replication on BTP720 | tableS10_btp720_replication.csv, tableS10_btp720_replication.md | in place | btp720_replication.json 8a64d3e2ca6b |
| Table S11. Bitter grouped cross-validation | tableS11_bitter_grouped_cv.csv, tableS11_bitter_grouped_cv.md | in place | bitter_cv.json aa822dba4fa3 |
| Table S12. AUC against similarity to training | tableS12_similarity_to_training.csv, tableS12_similarity_to_training.md | in place | similarity_analysis.json 4793ce841ba0 |
| Table S13. Bitter grouped CV: ours and xBitterT5 retrained | tableS13_bitter_cv_vs_xbittert5.csv, tableS13_bitter_cv_vs_xbittert5.md | in place | bitter_cv_xbit.json 77be0e1507e0 |
| Table S14. Docking enrichment under four scoring functions | tableS14_docking_scoring_functions.csv, tableS14_docking_scoring_functions.md | in place | docking_scoring_sensitivity.json 0c42d5af35c8 |
| Table S15. Docking into the experimental human sweet receptor structure | tableS15_docking_human_sweet_structure.csv, tableS15_docking_human_sweet_structure.md | in place | docking_human_sweet.json 67511eda511a |
| Table S16. Boltz-2 co-folding enrichment | tableS16_boltz_cofolding.csv, tableS16_boltz_cofolding.md | in place | boltz_enrichment.json 696466081857 |
| Table S17. Docking against published human CaSR activity | tableS17_casr_published_activity.csv, tableS17_casr_published_activity.md | in place | comparison.json 61c93af5ab02; docking.json 8eb0ec962851 |
| Figure S1. ESM ablations | figS1_esm_ablation.png, figS1_esm_ablation.pdf | in place | esm_ablation.json 788974c9e226 |
| Manuscript text (numbers resolved from the result files) | manuscript.md | in place | 39 result files |
| Supplementary methods and results (numbers resolved from the result files) | supplement.md | in place | 39 result files |
