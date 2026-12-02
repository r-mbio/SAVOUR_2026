# Reproducibility

Seeds are fixed in every script. The repository stores the result files from which the paper is built, so the paper can be rebuilt without re-running the analyses.

## 1. Rebuild the paper (minutes, CPU)

```bash
pip install -r backend/requirements.txt pytest
python paper_peptides/build_all.py
cd backend && python -m pytest tests/test_paper_peptides_build.py -q
```

`build_all.py` runs `make_figures.py`, `make_tables.py`, `build_manuscript.py` (resolves every `{{placeholder}}` from `backend/results` and every `[@key]` citation from the verified reference registry), `references/write_log.py` and `make_manifest.py`. The test fails if anything is missing or stale, or if a qualitative statement in the text is no longer true of the result files.

## 2. Re-run the analyses

Run the scripts from `backend/` (for example `python scripts/benchmark_official_fusion.py`). The ESM-2 embeddings and the receptor docking (GNINA, Boltz-2) need a GPU and external binaries; the docking tests skip when GNINA is absent. Third-party predictors (xBitterT5, iBitter-GRE, ESM-Umami, Boltz-2) must be installed from their own sources and were used as published.

| Script | What it does |
|---|---|
| `analyse_casr_published.py` | Endpoints fixed in results/validation/casr_published/PROTOCOL.md |
| `analyse_receptor_panel.py` | Is the receptor-panel enrichment real? Permutation null and a ligand-size baseline for results/receptor_panel/result.json |
| `applicability_domain.py` | Applicability domain and conformal calibration of the production taste_v2 scores for every shortlisted peptide |
| `benchmark_baselines.py` | Benchmark the taste_v2 models against re-implemented published method families, ablate them, and check calibration |
| `benchmark_bitter_cv.py` | Bitter peptides: grouped cross-validation over ALL bitter data we hold (our table + the public BTP640 and BTP720 files), with every model fixed in advance |
| `benchmark_btp720.py` | Replication on a second, untouched official bitter benchmark: BTP720 (576 training, 144 test peptides; file from the xBitterT5 repository) |
| `benchmark_esm_ablation.py` | ESM ablations for the taste-peptide classifiers: model size, layer, pooling and classifier head |
| `benchmark_neural.py` | Retrain the sequence-only neural baselines (CNN and Transformer encoder) on the CLEAN split used everywhere else in the peptide paper |
| `benchmark_official.py` | Apples-to-apples comparison on the OFFICIAL benchmark splits of the published umami (iUmami-SCM, UMP442) and bitter (iBitter-SCM, BTP640) predictors |
| `benchmark_official_fusion.py` | Official-split benchmark (UMP442 / BTP640) for the PRODUCTION recipe: ESM-2 + literature-feature logistic regression FUSED with the SMILES-derived chemistry member (random forest on RDKit descriptors + MACCS + Morgan counts, modules/taste/chem_fusion.py) |
| `benchmark_official_matched.py` | Does the gap to the newest bitter predictors survive (a) a matched decision threshold and (b) tuning our recipe on the BTP640 training file only? |
| `benchmark_published_predictors.py` | Head-to-head with newer published predictors on the OFFICIAL independent test files (iBitter/BTP640 test: 128 peptides; iUmami/UMP442 test: 89 peptides) |
| `bitter_cv_vs_xbittert5.py` | Compare xBitterT5, RETRAINED by its authors' code on our grouped folds (scripts/xbittert5_cv.py), with our models on the same out-of-fold peptides (results/benchmark/bitter_cv.json) |
| `boltz_enrichment.py` | Does Boltz-2 co-folding separate known taste-active from inactive peptides? Same peptides and AUC protocol as docking_enrichment.py |
| `build_background.py` | Build the background score distribution used to calibrate discovery |
| `build_docking_active_reference.py` | Build data/docking/active_reference.json: GNINA affinities of known taste-active peptides docked into each pocket |
| `build_docking_calibration.py` | Build the docking decoy-calibration table and run the re-docking control for every pocket |
| `build_receptor_ligands.py` | Collect the ligands used to test the receptor pockets: known agonists/antagonists by name (PubChem) and the bound ligands of the reference structures by chemical-component id (RCSB) |
| `build_receptor_pockets.py` | Choose the best structure per receptor target and build its docking pocket |
| `build_receptor_registry.py` | Build data/receptors/registry.json: for every in-scope human taste / oral receptor target, the UniProt accession, every experimental structure RCSB holds for it, and the AlphaFold DB model |
| `build_seed_core.py` | Build 'seed core' protein sets: proteins that are actually present in the mature seed, instead of a whole (mostly non-seed) proteome |
| `diagnose_casr_docking.py` | EXPLORATORY diagnostics (not pre-registered) for the CaSR gamma-Glu docking test: do charged (zwitterionic) ligands and deeper search change the result? python scripts/diagnose_casr_docking.py --variant charged|deep|charged_deep [--scoring vina] |
| `discover_peptides.py` | Find taste-active peptides in protein FASTA file(s) and recommend a process |
| `docking_enrichment.py` | Does docking separate known taste-active peptides from inactive ones? (enrichment test of the docking component) |
| `docking_human_sweet.py` | Does an experimental human sweet-receptor structure change the docking result? |
| `docking_scoring_sensitivity.py` | Does the docking negative result depend on the scoring function? |
| `eval_taste_models.py` | Evaluate several taste-model stacks on exactly the same held-out rows (the `test` partition of scripts/train_taste_v2.py: similarity-grouped, plus the v1 pipeline's own held-out peptides) |
| `make_receptor_table.py` | Write docs/RECEPTORS_TABLE.md: every receptor target with accession, structures available, our model's tier, pocket origin and controls, generated from the registry and tiers (never typed) |
| `model_v3_experiment.py` | Can a better model reach higher accuracy? A bounded, separate experiment ("v3"); it changes nothing that is frozen |
| `novelty_analysis.py` | Per-peptide novelty relative to the literature, judged against what random fragments would show by chance |
| `official_leakage_analysis.py` | How much does near-duplicate leakage inflate accuracy on the OFFICIAL iUmami / iBitter test sets? |
| `optimise_kokumi_umami.py` | Bayesian optimisation demo to maximise kokumi+umami while enforcing safety constraints |
| `prepare_docking_pockets.py` | Prepare real binding-pocket inputs for docking from the co-crystal structures |
| `prepare_human_sweet_pocket.py` | Add a human sweet-receptor pocket (T1R2/T1R3, PDB 9UTC, sucralose bound, VFT domains, cryo-EM 3.33 A, 2025) to the pocket set |
| `process_robustness.py` | How robust is the recommended enzyme process to the assumptions behind enzyme cost? |
| `protein_scores.py` | Protein-level score: which source protein is a richer (and sequence-specifically richer) source of a taste target? |
| `published_xbittert5.py` | Score the official BTP640 test peptides with the published xBitterT5-640 weights (cbbl-skku-org/xBitterT5-640, safetensors) using the authors' inference code |
| `rebuild_taste_dataset.py` | Rebuild a label-correct taste-peptide master table from the raw benchmark files |
| `repair_taste_labels.py` | Rewrite the curated umami / bitter seed tables and the combined multilabel tables from the label-correct master table (scripts/rebuild_taste_dataset.py -> data/peptides/taste_master.csv) |
| `reweight_docking.py` | Recompute `final_score` of stored docking results from their stored components (no re-docking) |
| `run_aroma_meaty_validation.py` | Can molecular structure alone predict whether a compound smells meaty or brothy? A computational validation on public odour data |
| `run_discovery_panel.py` | Run the discovery pipeline over many real proteins and flavour targets; build a report per run and a summary |
| `run_receptor_panel.py` | Dock every known control ligand into every receptor of its family and ask whether the cognate receptor stands out |
| `run_seed_mimic.py` | Whole-seed simulation on the SEED CORE sets (data/proteins/seed_core, built by build_seed_core.py: proteins actually present in the seed, not a whole proteome), with storage proteins dominating as they do in the real seed |
| `run_seed_report.py` | Full report (docking, PDF) for one seed-core run, e.g |
| `sequence_compatibility_eval.py` | Evaluate the rule-based sequence-compatibility (pharmacophore) score on all taste_master peptides, excluding the peptides of the docking enrichment run on which its weight in the docking score was chosen |
| `similarity_analysis.py` | Is a high score on an official test file explained by near-duplicates of training peptides? |
| `smiles_experiment.py` | Does a SMILES (molecular-graph) representation of the peptide add predictive information beyond sequence + ESM-2? |
| `toxicity_reference_check.py` | Compare our toxicity model with the published ToxinPred 3.0 recipe on ToxinPred 3.0's own data |
| `train_safety_models.py` | Train data-driven safety screens from public datasets |
| `train_taste_v2.py` | Train taste-activity classifiers (v2) with TRUE negatives and leakage-safe splits |
| `validate_casr_published.py` | Dock gamma-glutamyl peptides into the CaSR pocket and compare with published human-CaSR activity (Ohsu 2010 Table 1) |
| `validate_pocket_transfer.py` | Leave-one-out validation of template-based pocket transfer (and of the geometric finder) on structures where the true ligand site is known |
| `validate_receptor_docking.py` | Redocking validation of every ligand-defined (T1) receptor pocket: dock the structure's own bound ligand back and measure the heavy-atom RMSD to the real pose |
| `validate_release.py` | Validate the release model against an observed peptidomics table |
| `validate_release_blg.py` | Release model vs a real peptidomics table: bovine beta-lactoglobulin digested by porcine trypsin (1:200, 37 C, pH 8, 60 min, DH 11.97 %) |
| `verify_references.py` | Check every entry of modules/reporting/discovery_report.REFERENCES against Crossref (title, year, volume, pages, DOI) |
| `write_environment.py` | Write results/environment.txt: the Python and package versions and the git commit of the run, with no host name or user name |
| `xbittert5_cv.py` | Retrain xBitterT5 (the authors' code, hyperparameters and base model) on our grouped cross-validation folds of the bitter data, one fold per process |

Model and data files are Python pickles and PyTorch weights: load only files you trust. Odour data for `run_aroma_meaty_validation.py` are downloaded to a temporary folder (research use only), and only aggregate metrics are stored.
