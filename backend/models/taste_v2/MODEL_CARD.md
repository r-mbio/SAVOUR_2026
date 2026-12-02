# taste_v2 — model card

**What**: per-taste logistic-regression classifiers (kokumi, umami, bitter, sweet) on mean-pooled ESM2-650M
embeddings (best layer per task, chosen on validation) + 15 literature features, fused with a SMILES-derived chemistry model (RDKit descriptors / MACCS / Morgan counts; `modules/taste/chem_fusion.py`, docs/PEPTIDE_DISCOVERY.md section 2b). Held-out AUC vs random fragments (r4 split): kokumi 0.816, umami 0.763, bitter 0.932, sweet 0.766; AUC vs benchmark negatives: umami 0.79, bitter 0.77. The chemistry member adds about +0.01 AUC on average (docs section 2b).
Code: `scripts/rebuild_taste_dataset.py` → `scripts/train_taste_v2.py` → `scripts/eval_taste_models.py`.

## Why a v2, and what was wrong with the data

v1 was trained only on peptides that have *some* reported taste, so "not umami" meant "bitter or kokumi"; on random
protein fragments it scored high anyway (median umami 0.46, sweet 0.72). Worse, auditing the training tables against the
original benchmark repositories showed that the bulk import had **ignored their label columns**: verified *negative*
splits (gcForest, BitterPep-GCN / iBitter, iUmami, conglb) were stored as positives, and 716 sequences were both "umami"
and "bitter". The master table is therefore rebuilt from the raw files with each file's own label semantics, per-source
votes, and **contradictions dropped** (`data/peptides/taste_master.csv`, `taste_master_report.json`).

Clean table: kokumi 223 positives · umami 729 pos / 349 verified neg ·
bitter 546 pos / 507 verified neg · sweet 162 positives
(vs. ~1470 umami / ~1170 bitter "positives" before — roughly half of them were not positives).
Background negatives: random windows of real food proteomes (positive-unlabeled), split by source protein.

**Splits**: similarity groups (shared 5-mers) never straddle train / val / test; the v1 pipeline's own validation and test
peptides are also held out. Model choice used validation only; the test split was read once. The split is deterministic (`train_taste_v2.make_split`: sorted inputs, group id = smallest member) and stored in `split.csv`; evaluation and the benchmark assert they use exactly these rows. (The first version of the model was trained with a split built from a Python set, whose order is not reproducible; retraining on the deterministic split changed held-out AUCs by ≤ 0.015.)

## Held-out results (same test rows for every stack)

Positives vs. random protein fragments, and positives vs. **benchmark negatives** (the hard contrast):

Note: the v1 columns are the 2026-10-25 measurements of the old model on that day's split; the split has been re-drawn since (it changes whenever the training table changes), so v1 → v2 is indicative, not a paired comparison. The current v2 numbers are the right-hand values. (`v1_baseline_same_test` in metrics.json now re-scores with the loaded v2 model and is not a v1 measurement.)

| task | n test pos | AUC v1 → v2 | AP v1 → v2 | recall @5 % fragment-FPR v1 → v2 | AUC vs benchmark negatives v1 → v2 |
|---|---|---|---|---|---|
| kokumi | 38 | 0.816 → 0.843 | 0.463 → 0.493 | 0.39 → 0.50 | n/a |
| umami | 139 | 0.672 → 0.794 | 0.335 → 0.510 | 0.14 → 0.26 | 0.50 → 0.80 |
| bitter | 200 | 0.837 → 0.936 | 0.693 → 0.884 | 0.41 → 0.76 | 0.65 → 0.80 |
| sweet | 30 | 0.810 → 0.754 | 0.124 → 0.205 | 0.00 → 0.27 | n/a |

**What the “benchmark negatives” are.** They are the negative classes of the published benchmark sets, NOT experimentally verified non-tasters: in the iUmami-SCM set (UMP442) the “non-umami” peptides are *bitter* peptides taken from the authors' earlier work, and in the iBitter-SCM set (BTP640) the “non-bitter” peptides are BIOPEP peptides of *unknown* bitterness (“potential non-bitter”). “AUC vs benchmark negatives” therefore measures umami vs bitter peptides (umami) and bitter vs peptides of unknown taste (bitter); it is not evidence that a peptide lacks a taste. Kokumi and sweet have no negative class at all. Experimentally validated negatives exist in BPS-1000 (bitter; licence requires permission for systematic use).

Reading it: umami discrimination of benchmark non-umami peptides was at chance for v1 and is 0.80 for v2; bitter 0.65 → 0.80. **Sweet did not improve** (≈110 training positives, 29 test) — the production sweet score keeps the dedicated
SweetTasteModel + rules, not v2.

## Known limits
* Kokumi has ≈150 training positives and no benchmark negatives; treat kokumi scores as a ranking aid only.
* Outputs are class-balanced probabilities: rank them and calibrate against `data/background` (the discovery pipeline does);
  do not read them as frequencies.
* Public taste labels are literature-derived, partly concentration-dependent and of uneven quality.
* Background windows contain a few truly taste-active peptides (PU noise).
* Test sets are small (38 kokumi, 138 umami, 197 bitter positives): AUC differences of ±0.03 are within noise.

## Benchmark against simpler / published method families (`benchmark.json`, `results/benchmark/benchmark.md`)
Re-implemented SCM-style dipeptide propensity, AAC+DPC random forest / SVM, 15-feature logistic regression and ESM-2-only models were retrained on the identical split.
**taste_v2 is not significantly better than an AAC+DPC random forest for umami or bitter, the ESM-2 embedding alone matches ESM-2 plus the 15 features, and against
benchmark negatives simple dipeptide / single-feature methods match or beat it for umami and bitter.** Its clear advantage is over propensity scores and
physicochemical models for kokumi and sweet. Removing the random-fragment negatives costs ≈ 0.05–0.15 AUC. The sweet entry in the benchmark is the taste_v2 sweet classifier;
production sweet uses the dedicated sweet model plus rules. Calibration (reliability, ECE, Brier) is in the same file; scores are ranking scores, not frequencies.
