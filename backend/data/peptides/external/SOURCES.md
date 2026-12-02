# External peptide datasets (raw inputs of scripts/rebuild_taste_dataset.py)

| path | source | content / label semantics |
|---|---|---|
| iBitter_* | Shoombuatong/Dataset-Code — iBitter-SCM (BTP640) | 320 bitter vs 320 *potential* non-bitter peptides (train/test); the non-bitter class is BIOPEP peptides of unknown bitterness, not experimentally verified |
| iUmami_* | Shoombuatong/Dataset-Code — iUmami-SCM (UMP442) | 140 umami vs 302 non-umami peptides; the non-umami class is *bitter peptides* from the authors' earlier work, not verified non-umami |
| raw/gcforest | Tommylegend2021/Umami-gcForest | `*_label.csv` 1 = umami, 0 = non-umami; fasta headers `postive_*` / `negative_*` |
| raw/conglb | conglb/bitterness-of-peptide | train/val/test*.csv `taste`/`bitter` 1/0 (spaced sequences); `b1` fasta `…|1/0`; `b2/bitter.csv` BitterDB-style positives; `b3` multi-taste positives (Umami, Bitter, Sweet, Kokumi); `b4` umami / non-umami |
| raw/bitterpep_gcn | DiPizio-Lab/BitterPep-GCN | `labels.csv` 1 = bitter, 0 = non-bitter |
| raw/bipe | leleshidawang/BIPE | bitter peptides with thresholds (positives) |
| raw/tastepepai | leleshidawang/TastepepAI | fasta header code `[sour, sweet, bitter, salty, umami]`, `1` = reported (positives only) |

Safety training data (not stored here; see `scripts/train_safety_models.py`): ToxinPred3 and AlgPred2 (Raghava lab,
github.com/raghavagps), TasToxPred (TastepepAI). Protein sequences in `data/proteins/` are UniProtKB/Swiss-Prot (CC BY 4.0).

Cite the original publications when publishing results derived from these sets. Each source repository's own licence applies.

