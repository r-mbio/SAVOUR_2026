# Peptide discovery pipeline

Goal: from one or many complex proteins, find **individual peptides** that activate a requested flavour (umami, kokumi, meaty,
brothy, mouthfulness, sweet — or any weighted mix) **without** bitterness, off-flavour or toxicity, and recommend the **enzymes and
process conditions** that release them. Everything is a prediction; nothing here replaces synthesis, receptor assays and a sensory panel.

```
proteins ─► candidates ─► fast rule tier ─► deep model tier ─► hard constraints ─► rank ─► process search ─► reports + hand-off
(FASTA)     all 2-8-mers   all candidates    shortlist           bitter / off-flavour   percentile  one vessel:         protocols, order sheet,
            + enzyme       (~0.05 ms each)   (taste_v2 + rules)  toxicity / allergen    vs random   single enzyme or    assay panel, frozen
            release                                              releasable             fragments   cocktail, cheapest  predictions
                                                                                        + Pareto    food enzymes first
```

## 1. Stages

1. **Candidates** – every window of `min_length..max_length` residues (or enzyme digests when the universe is huge). For every
   food-grade endoprotease the pipeline checks whether the *exact* peptide is released (cleavable flanks, ≤ N internal missed sites;
   Pro-blocks and P1′-specific enzymes respected). Peptides that need an endoprotease **plus an exopeptidase** (aminopeptidase N,
   carboxypeptidase A/B) are only offered when `allow_research_grade_enzymes` is true, because those enzymes are research
   reagents (cost tier 3). `route` is `enzymatic`, `cascade` (endo + exo, i.e. a cocktail) or `synthesis_only`.
2. **Fast tier** – rule scorers (CaSR / T1R1-T1R3 pharmacophores, bitter rules, toxicity and allergen screens) for the whole
   universe → shortlist (top per target axis + literature-reported taste peptides).
3. **Deep tier** – the active model stack. Priority: `taste_v2` (ESM-2 650M embeddings + 15 literature features, logistic regression, fused with a SMILES-derived chemistry model — section 2b —
   per taste, trained with random-fragment background negatives and the benchmark negatives; see section 2) → v1 ESM-2 35M →
   CNN/Transformer → random forest → rules. The backend used is reported in every result.
4. **Hard constraints** – a peptide violating any of these is *excluded*, not down-ranked: reported bitter in the literature,
   toxicity flag, bitterness above `max_bitter` (default 0.35) or bitterer than 90 % of random fragments, off-flavour, length, MW,
   confidence, **must be releasable** (default on), target-score floor, and **indistinguishable from random protein fragments**
   (must beat 90 %). A curated literature record for the target taste earns the benefit of the doubt on bitterness up to the model's
   own decision threshold.
5. **Calibration against a null** – classifier probabilities are not meaningful on ordinary protein fragments.
   `data/background/background_windows.npz` holds the scores of 28,804 random windows (2–20 residues) from real food proteomes
   (rebuild with `scripts/build_background.py` after ANY scorer change); every candidate gets a percentile (share of same-length
   random fragments it beats) and an expected-chance-hits-per-1000 figure. Ranking uses the percentile.
6. **Ranking** – penalised percentile (bitter / off-flavour / toxicity / allergen), near-duplicate removal, Pareto flag
   (target ↑, off-flavour ↓, toxicity ↓).
7. **Process search – one vessel, cheapest food-grade enzymes first** (section 3).
8. **Evidence layers** – novelty versus the literature, applicability domain and conformal calibration, docking, protein-level score
   (section 6).

## 2. Models and their measured quality

All numbers are held-out, on a deterministic similarity-grouped split (`models/taste_v2/split.csv`), with intervals in the reports.

| Taste | Train positives | Test positives | AUC vs random fragments | AP | AUC vs benchmark negatives | Verdict |
|---|---|---|---|---|---|---|
| bitter | 283 | 197 | 0.93 | 0.86 | 0.77 | strongest |
| umami | 485 | 138 | 0.76 | 0.44 | 0.79 | moderate |
| kokumi | 147 | 38 | 0.82 | 0.45 | none | ranking aid only |
| sweet | 111 | 29 | 0.77 (v2 classifier with chemistry member; production sweet uses the dedicated model, ≈ 0.81) | 0.29 (dedicated: 0.12–0.24) | none | weak |
| toxicity (HGB) | ≈ 10,400 | 1,344 | 0.91 (0.80 for 4–8 residues) | 0.89 | n/a | learned model applied from 8 residues only (`TOXICITY_MIN_RELIABLE_LEN` in `modules/safety/learned_safety.py`); shorter peptides rely on rules |

* **Benchmark negatives are not verified non-tasters.** In the iUmami-SCM set the “non-umami” peptides are *bitter* peptides, and in
  the iBitter-SCM set the “non-bitter” peptides are BIOPEP peptides of unknown bitterness. “AUC vs benchmark negatives” therefore means
  umami-vs-bitter and bitter-vs-unknown. Kokumi and sweet have no negative class.
* **Honest comparison** (`scripts/benchmark_baselines.py`, `scripts/benchmark_official.py`, `scripts/model_v3_experiment.py`): taste_v2 is
  not significantly better than an AAC+DPC random forest for umami and bitter; ESM-2 alone matches ESM-2 + features; on the official
  iUmami / iBitter splits the recipe reaches accuracy 0.88 (umami; iUmami-SCM 0.865) and 0.84 (bitter; iBitter-SCM 0.844,
  BERT4Bitter 0.922), and the best protein-language-model stack reaches ≈ 0.89 / 0.91. Published accuracies of 0.95 (xBitterT5 on BTP640) were not reproduced here and are measured on a test set with near-duplicate neighbours of the training peptides (section 2a); on test peptides without a shared 5-mer our best stack scores 0.88.
* **Design strengths**: random-fragment negatives (removing them costs 0.05–0.15 AUC), calibration against random fragments, hard
  safety / bitterness / releasability constraints, conformal prediction sets (coverage of true test positives 93–100 % at a nominal 90 %).

## 2a. Comparison with published predictors

Published numbers are quoted from the papers (independent test sets of the authors' own pipelines); ours are produced here. Official-split rows are directly comparable
because the same official train / test files are used; the grouped-split rows are a stricter, leakage-free measure that the published tools do not report.

| Taste | Published (independent test) | This platform, official split | This platform, similarity-grouped split | Reading |
|---|---|---|---|---|
| **Umami** | iUmami-SCM ACC 0.865, MCC 0.679, AUC 0.898; UMPred-FRL ACC 0.888, MCC 0.735, AUC 0.919 (UMP-IND, 89 peptides); iUmami-DRLF (UniRep + logistic regression) reports ACC 0.921, MCC 0.815, AUC 0.956 on its independent test (figures from a search summary of the paper, not checked against the full text) | taste_v2 recipe ACC 0.876, MCC 0.707, AUC 0.930; best v3 (random forest) ACC 0.888, MCC 0.739, AUC 0.945 | AUC 0.79 | on par with iUmami-SCM and UMPred-FRL; **below iUmami-DRLF**, although with 89 test peptides a 0.89 vs 0.92 difference is about three peptides |
| **Bitter** | iBitter-SCM ACC 0.844, MCC 0.688; BERT4Bitter ACC 0.922; xBitterT5-640 ACC 0.953, MCC 0.906, AUC 0.968 (BTP640, 128 peptides) | recipe ACC 0.836, MCC 0.676, AUC 0.948; best v3 (stack) ACC 0.906, MCC 0.812, AUC 0.973 | AUC 0.90 | recipe ≈ iBitter-SCM; v3 stack just below BERT4Bitter and **below xBitterT5** |
| **Kokumi** | KokumiPD (J Chem Inf Model 2024, doi:10.1021/acs.jcim.3c01728): database of 285 kokumi *compounds* (not peptide-only) and molecular-structure models (MLP / SVM / RF on fingerprints, WeaveGNN); kokumi vs non-kokumi AUC 0.94 for WeaveGNN, 0.78–0.92 for the others; web platform kokumipd.com with online prediction | – | AUC 0.82 vs random protein fragments (38 test positives, peptide sequences only) | **not comparable**: different task (compounds vs other flavour compounds), representation (graph / fingerprint vs sequence) and negatives; no peptide-sequence kokumi benchmark found |
| **Sweet** | no dedicated, benchmarked sweet-**peptide** sequence classifier found. Sweet peptides are screened with molecule-level sweetness models (BitterSweet 2019, VirtuousMultiTaste npj Sci Food 2024, graph neural networks) followed by T1R2/T1R3 docking (IJMS 2024, J Dairy Sci 2026) | – | AUC 0.78 (29 test positives) | no like-for-like comparator; those screening papers report electronic-tongue checks of a few peptides, not classifier metrics |
| **Toxicity** | ToxinPred 3.0: extra-trees on AAC+DPC AUC 0.95, ACC 0.89, MCC 0.78; hybrid with motifs AUC 0.98, MCC 0.81 (independent set) | – | our production model on ToxinPred 3.0's own test rows: AUC 0.940, MCC 0.75 (0.914 after removing near-duplicates); a faithful re-implementation of the ToxinPred 3.0 recipe on the same data reproduces its published numbers (AUC 0.955, MCC 0.79). For 4–8 residues: 0.857 vs 0.906 (n = 69; 0.797 vs 0.891 after filtering, n = 48) | **slightly below** the published recipe overall, clearly lower for 4–8-mers; the pipeline applies the learned model only from 8 residues, so the shortlist is barely affected (`scripts/toxicity_reference_check.py`) |

**Why the official-split accuracies are optimistic.** In the official iUmami / iBitter test sets, 25 % / 34 % of all test peptides (about 70 % of those with ≥ 5 residues) share a 5-mer with a training
peptide, and 27–29 % have a training neighbour at ≥ 0.8 similarity. The same models score clearly higher on that near-duplicate part than on the rest: for bitter the stacked model reaches accuracy 0.955 on test
peptides that share a 5-mer with the training set (n = 44) and 0.881 on those that do not (n = 84); the recipe 0.886 vs 0.810 (`scripts/official_leakage_analysis.py`, `results/benchmark/official_leakage.md`).
The published 0.92–0.95 figures cannot be re-run here, but they are measured on this same test set, so part of them is very likely this near-duplicate advantage. Our grouped split removes such neighbours by
construction, which is why its AUCs are lower and are the better guide to new peptides.

**Other published or online predictors found (not run here)** — from a systematic search of OpenAlex, PubMed and Europe PMC (October 2026); an earlier version of this document wrongly stated that no kokumi predictor existed.
* *Umami*: iUmami-SCM, UMPred-FRL (web server), iUP-BERT (web server), Umami-MRNN (web server), iUmami-DRLF (UniRep + logistic regression), UmamiPredict, VirtuousUmami (SMILES-based), **Umami-Transformer** (Food Chem 2025; reports accuracy 0.965, MCC 0.889 — evaluation protocol not checked, such figures
  usually come from random splits), and further 2026 hybrid-feature and multimodal models.
* *Bitter*: iBitter-SCM, iBitter-Fuse, BERT4Bitter (web servers), xBitterT5 (web server, GitHub, weights), Bitter-RF, CPM-BP; BitterDB and BPS-1000 as data resources.
* *Kokumi*: **KokumiPD** (database of 285 kokumi compounds plus fingerprint / graph models and an online prediction service) and an integrated machine-learning + molecular-dynamics study of CaSR-mediated kokumi (LWT 2026).
* *Sweet*: molecule-level sweetness models (BitterSweet, VirtuousMultiTaste, a 2025 chemical language model) used for peptide screening; no sweet-peptide sequence benchmark found.
* *Salty and sour*: SaltyMeta (2026, curated salty-peptide benchmark and protein-language-model web tool), AI-guided salty peptide discovery (npj Sci Food 2026), machine-learning classification of sour peptides (J Dairy Sci 2026).
* *Multi-taste and resources*: TastePepAI / TastePepMap (five basic tastes, a peptide generator and database, no kokumi), BIOPEP-UWM, Peptipedia, AutoPeptideML (generic builder); reviews: *A survey on computational taste predictors* (2022), *Intelligent discovery and precision regulation of taste peptides* (npj Sci Food 2026).
Scoring our shortlist on third-party web servers would send the sequences outside this project and was not done. None of these tools was evaluated on our split, so the comparisons above are against their own reported numbers.

## 2b. Does a SMILES representation help? (tested 2026-10-27)

For standard residues the SMILES is computed from the sequence, so it can only add a different inductive bias. `scripts/smiles_experiment.py` tests Morgan count fingerprints, RDKit 2-D descriptors, MACCS keys and a ChemBERTa embedding (logistic regression / random forest), early fusion with ESM-2 + features, and a rank-average late fusion with the sequence model (chemistry member chosen on validation, never on test). Same grouped split, paired bootstrap, and four further random grouped splits (`results/benchmark/smiles_experiment.md`).

| Taste | taste_v2 AUC | Best fusion AUC (Δ vs taste_v2 [95 % CI]) | Other 4 splits: mean Δ, splits better | Reading |
|---|---|---|---|---|
| bitter | 0.908 | 0.933 (+0.025 [+0.012, +0.039]); descriptors alone 0.938 | +0.017, 4/4 | **real, modest gain** (AUC vs benchmark negatives 0.75 → 0.77–0.80) |
| umami | 0.781 | 0.803 (+0.022 [+0.004, +0.039]) | +0.018, 4/4 | **real, modest gain** |
| kokumi | 0.844 | 0.853 early fusion (+0.010 [−0.000, +0.020]) | +0.007, 4/4 | consistent sign, within noise |
| sweet | 0.784 | 0.802 (+0.019 [−0.017, +0.056]) | +0.006, 3/4 | no evidence |

**Adopted in the production models** (r3, 2026-10-27; unchanged in r4). Per task a chemistry model (RDKit descriptors / MACCS / Morgan counts; logistic regression or random forest) is fitted on train, the candidate with the best fused validation AP is kept, and it is used only if it is not worse than the sequence model on validation (the first rule, +0.01 AP, was relaxed after the four independent splits showed consistent gains; test rows were not used for the choice). The two scores are fused as the mean of standardised logits (`modules/taste/chem_fusion.py`).

**Honest size of the effect.** Difference in AUC vs random fragments between the fused production model and the sequence-only model, on six different grouped test splits (four robustness splits of the experiment, the r3 split, the r4 split): bitter +0.017 (4/4), +0.014, +0.008; umami +0.018 (4/4), +0.017, −0.011; sweet +0.006, +0.03, −0.027; kokumi +0.007, −0.003, +0.013. Only bitter is positive almost everywhere and significant on one split; umami, sweet and kokumi are consistent with zero. The expected gain is therefore about +0.01 AUC for bitter and umami, not a step change. Absolute AUCs also move by ±0.02–0.04 between splits (r3 → r4: bitter 0.942 → 0.932, umami 0.801 → 0.763, sweet 0.813 → 0.766, kokumi 0.841 → 0.816) because the deterministic split is re-drawn whenever the training table changes; the r4 table is the current reference.

Original experiment: SMILES-derived features raise bitter and umami AUC by about 0.02 (not toward 0.95), do nothing demonstrable for kokumi and sweet, and the chemical language model alone is no better than simple descriptors. Caveats: about ten variants were compared on one test split (the other four splits and validation-only selection of the fusion member are the guard against picking a lucky one); 38 kokumi and 29 sweet test positives cannot resolve gains this small. The larger potential benefit, encoding γ-glutamyl and other modified peptides, is untested because no such labels are in the training data.

## 2c. Gamma-glutamyl and other modified peptides (found and fixed 2026-10-27)

**Error found.** The curated kokumi seed listed the literature γ-Glu peptides (γ-Glu-Val-Gly, γ-Glu-Cys-Gly = glutathione, γ-Glu-Leu, …) under their plain sequences (`EVG`, `ECG`, `EL`, …) with a `gamma_glu` flag that no code used. Consequences: (i) nine α-peptides were training positives for kokumi although the source molecules are γ-linked isopeptides; (ii) the literature-feature `gamma_glu_like` (a leading E-V / E-L / … motif or "ECG") was one of the 15 model inputs and the rule tier's largest kokumi term, so α-Glu-X peptides released from proteins were rewarded as "γ-Glu-like". CaSR activity of these compounds depends on the isopeptide bond, and a protein hydrolysate only contains α-linked peptides, so that evidence did not apply to hydrolysate peptides.

**Fix.** Modified peptides now have their own notation (`modules/peptides/modified.py`): `g<rest>` = γ-Glu on the N-terminus (gVG, glutathione = gCG), `p<rest>` = pyroGlu; lower case is reserved for these. They are removed from the plain-sequence data (`data/seed/known_modified_kokumi.csv`, `data/peptides/taste_modified.csv` with SMILES), `gamma_glu_like` / `glutathione_like` are false for every plain sequence, and the models were retrained (r4). SMILES are built exactly (glutathione matches the reference structure; γ-EV ≠ α-EV; tests in `tests/test_modified_peptides.py`).

**What can be said about γ-Glu peptides now.** There is no trained model (nine positives, no γ-negatives): `modules/taste/modified_scorer.py` reports only the SMILES, the α-isomer and the Morgan similarity to the known actives. They cannot come from protein hydrolysis; they are made by γ-glutamyl transpeptidase / glutaminase transpeptidation (research-grade enzymes in the registry) or synthesis. `scripts/modified_kokumi_panel.py` therefore designs a **wave-2 CaSR panel** (`results/HANDOFF/wave2_gamma_glu_panel.csv`, 48 peptides): the 9 CaSR-tested literature actives as positive controls, their 9 α-isomers as controls (the test that the isopeptide bond is needed), and 30 γ-Glu-X-Y tripeptides that are absent from the literature, chosen max-min diverse so that the assays give new actives and the γ-negatives no database contains. **KokumiPD (found on Zenodo, 2026-10-27, CC-BY-4.0, 10.5281/zenodo.10043799)** lists 73 further γ-Glu peptides reported as kokumi (positives only, receptor not necessarily tested). They are staged by `ingest_labels.py kokumipd`, extend the similarity reference of the scorer to 74 peptides, and made every γ-Glu-X / γ-Glu-X-Gly redundant for a new panel. Assay results in this notation (`ingest_labels.py assay`) populate `taste_modified.csv`; a model for modified peptides becomes possible once γ-negatives and more positives exist (KokumiPD or the wave-2 assays).

## 3. Process search

Every recommended process runs in **one vessel at one pH and temperature**: a **single enzyme** (preferred) or a **one-pot cocktail**
whose enzymes are added together. There is no sequential cascade, no separate debittering step and no ultrafiltration.

* **Candidates**: every single endoprotease; two-enzyme cocktails (endo + endo, endo + glutaminase); a third enzyme added to the best.
  A cocktail runs at the shared pH / temperature that keeps its least active member as active as possible and is rejected if any member
  stays below 25 % relative activity. Endoproteases cut the union of their cleavage sites, exopeptidases and modifiers act on the pool,
  and the total dose is shared equally (`modules/hydrolysis/sequential_hydrolysis.run_cocktail_hydrolysis`).
* **Objective**: predicted share and number of target peptides, constraint-passing share, desirability, minus penalties for pool
  bitterness and toxic share, minus an **enzyme-cost charge** (`enzyme_cost_weight`, default 0.5). Cost = Σ (tier weight × dose %), tier
  weights 1 : 3 : 10 for tier 1 (commodity food enzymes: Alcalase, Neutrase, papain, bromelain, *A. oryzae* protease), tier 2 (specialty:
  ficin, trypsin, pepsin, glutaminase, prolyl endopeptidase) and tier 3 (research-grade or very expensive: aminopeptidase N,
  carboxypeptidases, GGT, protein-glutaminase). **The tiers and weights are assumptions, not prices.** Tier 3 is off unless
  `allow_research_grade_enzymes` is set.
* **Single-enzyme preference**: a single enzyme receives +0.05 in the ranking, so a cocktail is recommended first only when it wins by
  more than that.
* **Heat**: for meaty / brothy targets a post-hydrolysis Maillard step (temperature, time, sugar) is searched under the safety limits;
  it also inactivates the enzymes. Otherwise use the mildest effective heat or a pH drop. Heating changes peptides chemically
  (pyroglutamate formation, deamidation, oxidation); this is **not modelled** — check by LC-MS/MS (the protocol and Gate G4 require it).
* **Robustness** (`scripts/process_robustness.py`): the reported process stays on top in a median 92 % of 4,000 random cost assumptions
  (at least half of the draws in 19 of 21 runs); ignoring cost would change the top process in 4 of 21 runs.
* The top processes are verified with a full simulation (safety gate, Maillard, volatiles) and turned into a recipe.

## 4. Receptor docking (optional, `run_docking_top`)

Top peptides are docked with GNINA (CPU) into the orthosteric pocket of each template, defined by the co-crystal ligand (CaSR 5K5S L-Trp;
T1R2a/T1R3 ligand-binding domain 5X2M L-Gln for umami *and* sweet; TAS2R14 8RQL flufenamic acid), prepared by `scripts/prepare_docking_pockets.py`.
A pose counts only if it lies inside the pocket; GNINA affinity, CNN pose score and interaction contacts are reported.

* **Enrichment test** (`scripts/docking_enrichment.py`, known actives vs length-matched inactives, 40 + 40 per set): GNINA affinity and the
  decoy-calibrated structural score do **not** discriminate (AUC ≈ 0.5 in every pocket, intervals include 0.5), whereas the
  pharmacophore score does (0.84 umami vs benchmark negatives, 0.72 kokumi, 0.57 bitter).
* **Therefore** `final_score` = pharmacophore score (`PHARMACOPHORE_WEIGHT = 1.0` in `modules/docking/taste_receptor_docking.py`); the GNINA terms are
  reported for inspecting the binding mode only. `scripts/reweight_docking.py` recomputes stored results without re-docking. The pharmacophore encodes the
  same literature knowledge as the taste rules, so docking is not independent evidence.
* Decoy calibration (`scripts/build_docking_calibration.py`): 25 length-matched random fragments per length class and pocket; failed decoys are replaced
  by fresh ones; re-docking controls land 0.3–1.5 Å from the crystal pose.
* Caveats: the umami pocket is a medaka T1R2a/T1R3 homolog, bitterness is a single receptor (TAS2R14), and docking cannot show agonism.

## 5. Maillard step and aroma compounds

`modules/chemistry/maillard_mechanistic.py` integrates a mass-action ODE system (sugar, lysine and N-terminal amines, Amadori products,
dicarbonyls, melanoidins, HMF, acrylamide, CML, Strecker aldehydes) with Arrhenius rates in real units. Prefactors are anchored to literature
orders of magnitude, not fitted to your material. It runs on the actual hydrolysate inside every simulation, is combined conservatively with
the rule-based model, and drives the meaty / brothy heat-step search together with compound-level odorants ranked by odour activity.

## 6. Evidence layers (reviewer-facing)

| Script | What it does | Output |
|---|---|---|
| `scripts/benchmark_baselines.py` | re-implemented published method families (SCM-style dipeptide propensity, AAC+DPC random forest / SVM, 15 features, single best feature, ESM-2 only) on the identical split; paired bootstrap, ablations, calibration | `results/benchmark/`, `models/taste_v2/benchmark.json` |
| `scripts/benchmark_official.py` | recipe and baselines trained on the **official** iUmami-SCM / iBitter-SCM train files, tested once on the official test files | `results/benchmark/official.{json,md}` |
| `scripts/model_v3_experiment.py` | separate experiment: ESM-2, ESM-1v, ProtT5 and a stacked ensemble (not used by the frozen predictions) | `results/benchmark/v3_experiment.md` |
| `scripts/applicability_domain.py` | applicability domain + split-conformal p-values / prediction sets with measured coverage | `results/analysis/applicability_domain.csv` |
| `scripts/novelty_analysis.py` | nearest known taste peptide, sub-/super-string and scramble relations, each against random fragments of the same length | `results/analysis/novelty_per_peptide.csv` |
| `scripts/protein_scores.py` | protein-level hit density vs composition-preserving shuffles (z, empirical p) | `results/analysis/protein_scores.csv` |
| `scripts/process_robustness.py` | re-scores all evaluated processes under random cost assumptions | `results/analysis/process_robustness.csv` |
| `scripts/docking_enrichment.py` | AUC of each docking component for known actives vs inactives | `results/analysis/docking_enrichment.md` |
| `scripts/toxicity_reference_check.py` | re-implements the ToxinPred 3.0 recipe (extra-trees on AAC+DPC) on its own CSV data without running third-party code, checks it against the published numbers, and evaluates our toxicity model on the same rows by length | `results/benchmark/toxicity_reference.md` |
| `scripts/verify_references.py` | checks every report reference against Crossref (15 of 15 journal references matched; the FAO/WHO report was checked by title) | `results/references_check.json` |

Novelty: of 319 shortlisted peptides, 35 are exact literature matches and 150 are novel within chance; at 5–8 residues about half contain a
known taste peptide as a motif, against 16–27 % of random fragments.

## 7. Reports and the experiment hand-off

* `modules/reporting/discovery_report.py` (+ `report_content.py`, `advanced_figures.py`, `novelty.py`) writes a self-contained HTML + PDF report per run:
  an at-a-glance verdict, top-five peptide cards with an evidence checklist, receptor evidence, process choice, a **step-by-step production protocol**
  (single hydrolysis step, chemical-stability notes, verification design), a **laboratory validation protocol** (synthesis QC, receptor assays, assay
  panel, five go / no-go gates), model reliability, methods and references. CLI `--report`; API `make_report: true`; batch `scripts/run_discovery_panel.py`.
* `scripts/build_handoff.py` assembles `results/HANDOFF/`: `wave1_order.csv`, the full order sheet (with novelty, applicability and conformal columns),
  the process sheet, `results_return_template.csv`, the 24 reports and `validation_supplement/SUPPLEMENT.md`.
* **Pre-registration**: `scripts/freeze_predictions.py` writes `results/FROZEN/` (predictions, SHA-256 manifest including the code commit, analysis plan with a power
  calculation); `scripts/evaluate_frozen.py` refuses to run if any hashed file changed. Git tags `prereg-wave1` and `prereg-wave1-r1` (wording-only revision before any assay).
* **Reproducibility**: the train / validation / test split is deterministic (`train_taste_v2.make_split`, stored in `models/taste_v2/split.csv`); the project is its own git repository.

## 8. Flavour targets

| target | weights | notes |
|---|---|---|
| `umami` | umami | T1R1/T1R3 |
| `kokumi` | kokumi | CaSR; γ-glutamyl peptides cannot be represented, α-linked proxies are scored |
| `umami_kokumi` | 0.5 / 0.5 | |
| `meaty` | meaty 0.5, umami 0.25, kokumi 0.25 | *heuristic*: Cys/Met Maillard-thiol precursors + similarity to the reported beefy-meaty peptide KGDEESLA; allows sulfur, suggests heat |
| `brothy` | brothy 0.5, umami 0.3, kokumi 0.2 | Met/Cys-rich umami peptides |
| `mouthfulness` | 0.5 / 0.5 | |
| `sweet` | sweet | weakest model |
| custom | any weights over the six axes | `taste_weights` |

## 9. Use

```bash
# CLI (writes JSON, CSV, Markdown and, with --report, the HTML/PDF report)
python scripts/discover_peptides.py data/proteins/soy_storage.fasta --target meaty --report --dock-top 5 --out results/discovery
python scripts/discover_peptides.py my.fasta --weights umami=0.6,kokumi=0.4 --max-bitter 0.2 --enzymes alcalase,trypsin,papain
python scripts/discover_peptides.py my.fasta --target umami --allow-research-grade --cost-weight 0.2     # allow tier-3 enzymes, weaker cost charge

# API
curl -X POST localhost:8000/api/discover/peptides -H 'content-type: application/json' -d '{
  "source": {"name": "soy", "source_type": "soy", "fasta_sequences": [">p\nMKV..."]},
  "target": "umami_kokumi", "top_n": 25, "enzyme_cost_weight": 0.5, "allow_research_grade_enzymes": false}'
```
`GET /api/discover/targets`, `/proteins` (real UniProt sets), `/validation` (benchmark, official benchmark, novelty, conformal, robustness, docking enrichment,
frozen-prediction manifest), UI page `/discover` (including a “How reliable are these predictions?” panel).

## 10. Reading the output

* `target_score` – weighted raw model score; `background_percentile` – the calibrated figure (0.99 ⇒ beats 99 % of random fragments of the same length).
* `evidence: literature` – exact match in the curated seed tables; `predicted` – model only.
* `releasing_enzymes` – enzymes that release this exact peptide (with internal missed-site count).
* `confidence` – 0.3 for rule-only scores; for `taste_v2` the margin to the validated decision threshold.
* Process cards report mode (`single` / `cocktail`), shared pH and temperature, dose per enzyme, relative enzyme cost and tier, predicted target-peptide share, pool
  bitterness, toxic share and DH — **pool-level predictions**, not yields.

## 11. What it cannot do (read before using results)

* Input is limited to 500,000 residues per request; split whole proteomes or pre-select proteins.
* No wet-lab validation yet: every score is a prediction. The pre-registered wave-1 panel (69 peptides, ≈ 87 % power for a 50 % vs 15 % hit-rate difference) is the test.
* Taste labels in public data are sparse and noisy; the benchmark negatives are not verified non-tasters; kokumi and sweet have no negative class.
* The toxicity model is trained on 4–35-residue peptides; di- and tri-peptides are not screened by it.
* The allergen screen is sequence identity (≥ 6 contiguous residues), a hazard flag, not IgE reactivity.
* Abundance, kinetics and process predictions are relative heuristics; the cocktail model is simple (union of cleavage sites, equal dose sharing, no enzyme–enzyme interactions).
* Chemical changes of peptides during heating are not modelled.
* More training data: public sources are exhausted (); BPS-1000 needs written permission; your assay results are the real next dataset.


**r5 (2026-10-28).** Retrained with the KokumiPD standard peptides added (kokumi +4, umami +6, bitter +40, sweet +2) and a fix that stops lowercase modified codes (gC, gL) entering the table as plain sequences. Held-out AUC vs random fragments on the re-drawn split: kokumi 0.843, umami 0.794 (0.801 vs benchmark negatives), bitter 0.936 (0.798), sweet 0.754. The split changes with the table, so these are not paired with r4; the kokumi change (+4 positives) is mostly split noise. Wave 1 is now 69 peptides (30 candidates, 33 controls, 6 assay controls), simulated power ≈ 87 % for 50 % vs 15 % hit rates.

## Pure-protein screen (exploratory, 2026-10-28; archived 2026-11-16)
An exploratory run of 18 single, commercially available proteins (outside the pre-registered wave-1 panel and outside the current soy and pea seed-storage scope) was removed from the repository on 2026-11-16 together with its script and results, and kept in the archive folder next to the repository. Its protein sequences stay in `backend/data/proteins/pure/` (used by `scripts/run_feedstock_hydrolysis.py`). Its conclusions are not relied on anywhere in the current documents or papers.

## Whole-seed simulation with storage-protein weights (exploratory, 2026-10-28)
`FoodSource.protein_weights` (optional; empty = every protein equal, as in all frozen runs) lets a seed be simulated with its storage proteins dominating the pool: the weight scales each peptide's simulated abundance by its parent protein's mass share, so it changes the process recommendation and yield, not which peptides are scored. `scripts/run_seed_mimic.py` runs soy, pea, wheat and rice flat and seed-weighted (the earlier whole-proteome version of this run is no longer in the repository; see the correction below; current results are in `backend/results/seed_core/`). The group shares (soy: glycinin 0.35, β-conglycinin 0.30; pea: legumin 0.30, vicilin 0.20, convicilin 0.15, albumins 0.10; wheat: gliadins 0.35, glutenins 0.30; the rest shared equally) are assumptions to replace with cultivar or supplier analysis. Weighting raised the target share of the pool 3–5× and changed the best process for soy and pea, so flat-proteome results should not be read as a model of a real seed. The pea seed result rests on a single released target.

**Correction (2026-10-28): seed core replaces whole proteomes.** The whole-proteome files are the reviewed UniProt entries of a species, include leaf and plastid proteins that a seed does not contain, and are not a model of what is expressed. The seed-mimic results above are therefore superseded; their output folder `backend/results/seed_mimic/` was removed on 2026-10-31 (recoverable from git history) and the numbers quoted above are kept only as a record of the correction. `scripts/build_seed_core.py` builds seed-core sets (`backend/data/proteins/seed_core/`: storage proteins plus oleosins, inhibitors, lectins, lipoxygenases and LEA proteins, with obvious non-seed entries removed; soy 29, pea 27, wheat 65, rice 38 proteins) and `scripts/run_seed_mimic.py` runs them flat and storage-weighted (`backend/results/seed_core/summary.csv`). On the seed core the weighting changes the recommended process only for soy and rice, the pea and wheat recommendations are the same flat or weighted (pea: papain alone, grade B; wheat: bromelain alone, grade C), and the target share of the pool moves by at most about 30 %, so the earlier 3–5× shifts came from the non-seed proteins. The sets are a curated approximation, not a measured proteome; group shares are assumptions (rice: glutelin 0.60, prolamin 0.08, globulins 0.10) to be replaced by cultivar or supplier data or by seed proteomics.

## Report wording corrected (2026-11-03)
A review of a stored report found statements that the numbers did not support. They are fixed in `modules/reporting/report_content.py` and `discovery_report.py`, and every stored report was rebuilt from its stored result (no re-computation).
- **"Literature support" was inaccurate in three ways, and the line "N of the top 10 match reported taste peptides, which independently supports the ranking" was wrong.**
  1. *It ignored the run's target.* A sequence counted as literature if it carried any non-bitter label, so a peptide reported only as umami counted as support in a kokumi run. Support is now judged against the taste the run is aiming for; a peptide reported only for another taste is labelled so and gets no tick.
  2. *It did not distinguish a paper from a database.* Of the 13 "literature" peptides in the soy panel's top 25, only 3 name a paper in our data (ESE and EEGSK: Kuroda 2012; KGDE: Seki 2007); 10 rest on database or machine-learning benchmark files (gcforest, TastePepAI, TasteDB) or on the project's own seed table with no reference (TEA, DSAV). Those files list many of the same peptides (ESV, for example, appears in gcforest, TasteDB and TastePepAI), so agreement between them is not independent evidence. The report now says "cited paper", "database-listed" or "reported for another taste", and names the papers. The citations (Kuroda 2012, Seki 2007 and the others) are as recorded in our tables and are **not** in the verification record (); nobody has checked that those papers report those peptides.
  3. *The model was trained on them.* All 13 were in the training or validation partition (`models/taste_v2/split.csv`), so a high score on them is recall. The report says how many are, the checklist tick is "Independent literature support" and is left unassessed for them, and the integrity line is a NOTE.
  Consequences elsewhere: the assay-panel "literature positives" are no longer described as "independent" curated sources and now prefer peptides with a named paper (check the source before using one as a positive control); the hand-off sheet's `literature_match` column now reads *cited paper*, *database only*, *other taste only* or *no*, and a database listing alone no longer raises a peptide to priority tier 1.
- **The headline "Promising shortlist" was fixed text.** It now follows the evidence: if fewer than three of the top five clear the 99th percentile of random fragments, it says the signal is weak and why (with 100,000+ candidates screened, some reach the 96th percentile by chance).
- **A toxicity score of 0.00 was reported as "very low risk".** It is a rule-based screen and 0 means no rule fired. The tick is now "No toxicity flag" and the table caption says so.
- **The docking line said "validated, decoy-calibrated pose".** It now says the peptide sits inside the pocket, a geometric check that does not show activity (the known-ligand enrichment is modest, see `docs/RECEPTORS.md`).
- Raw identifiers (`aspergillus_oryzae_protease`) no longer appear in prose; "Novelty: literature" (not a novelty class) is replaced by a plain status; the repeated per-peptide paragraph is replaced by one that leads with numbers and drops filler.
- **The twin now has a written report** (`GET /api/twin/{name}/report.md`, `modules/twin/report.py`): whether it can be relied on (committed forecasts only), what each batch showed, what the data changed, the alarm, the mechanism or lot results where they apply, and what it cannot tell you.

## Scope for soy and pea: seed storage proteins only (2026-11-04)
The commercial target is the seed protein, so deliverables use the seed storage protein sets (`data/proteins/soy_storage.fasta`, 14 proteins: glycinins, beta-conglycinin subunits, Kunitz and Bowman-Birk trypsin inhibitors; `pea_storage.fasta`, 16 proteins: legumins, vicilins, convicilins, albumins). The whole-proteome runs (`soy__*`, `pea__*`, 439 and 402 reviewed entries) remain in `results/panel/` as platform results but are **not** deliverables: they also contain leaf, chloroplast and nuclear proteins (for example photosystem I PsaA, VIPP1, 4-coumarate-CoA ligase), and a first six-peptide check drawn from them found that five of the six peptides came from such proteins. The package for the experiment team is `results/HANDOFF_seed_storage/` (7 runs); the four-peptide score check (one high and one low per source) is `results/validation_trio_seed.csv` (`scripts/pick_validation_trio.py --sources soy_storage,pea_storage`). The earlier mixed package `HANDOFF_soy_pea` was removed.

**What "highest scored" means in the four-peptide check** (`scripts/pick_validation_trio.py`, `results/validation_trio_scan.md`). The composite rank in a report also weighs bitterness, toxicity and releasability, so rank 1 is not the highest umami + kokumi score. The check uses the calibrated percentile of the target score (the number the reports call "stands out"), restricted to new predictions. A wider scan found that the highest-scoring candidates in both seed storage sets are Glu / Asp-rich peptides (many at the 100th percentile) with predicted bitterness 0.22 to 0.34, which the reports leave out; the picks are the highest-scoring peptides the platform reports. Because the model's top scores are dominated by acidic composition, a clear difference between the high and the other two peptides could reflect acidity as much as the platform's sequence-level score.

**Water solubility** (`modules/peptides/solubility.py`, 2026-11-04). There is no measured peptide solubility data in the repository, so the platform has no trained solubility model. What exists is a screen that applies supplier guidance: GenScript's *Peptide Solubility Guidelines* (read in full) give the charge scheme (-1 for Asp, Glu and the C-terminus, +1 for Arg, Lys, His and the N-terminus), "try water first below six residues" and the solvent order by charge; the hydrophobicity thresholds (half or more hydrophobic, or entirely hydrophobic) are my reading of Sigma-Aldrich and Biorbyt guidance that I saw only as search summaries, and "hydrophobic" is my definition (positive Kyte-Doolittle value). The result (`likely_soluble`, `check`, `likely_poor`) is a rule of thumb that has not been compared with any measurement. It is applied to the four-peptide check (both peptides in each source must be `likely_soluble`; the first pea low candidate, DKII, was dropped because it is net neutral and half hydrophobic), added to the hand-off order sheet for all 92 peptides (72 likely soluble, 19 check, 1 likely poor), and the return template has a column for the observed result so the screen can be tested.
