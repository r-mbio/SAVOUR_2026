# What scores highest in the seed storage proteins (scan, 2026-11-04)

Every candidate peptide (3 to 6 residues) from the soy and pea seed storage protein sets was screened with the platform's fast score; the top 3,000 per source by that score were
then deep-scored, and the ones that are new predictions (not in the model's training or validation data, no curated-table entry, no Cys / Met / Trp, no toxicity or allergen flag,
predicted bitterness <= 0.35, the platform's own limit) were ranked by calibrated percentile and then by target score. This is far larger than the engine's own shortlist.

```
soy_storage: 19264 candidates -> 3000 deep-scored (top by fast score) -> 2457 eligible after deep scoring
   EDEGE   percentile 1.0000  target 0.832  bitter 0.269
   EDEEE   percentile 1.0000  target 0.828  bitter 0.269
   DDEEE   percentile 1.0000  target 0.821  bitter 0.245
   EEEDE   percentile 1.0000  target 0.820  bitter 0.282
   EDEEY   percentile 1.0000  target 0.820  bitter 0.325
   DEDEE   percentile 1.0000  target 0.816  bitter 0.223
   DEEED   percentile 1.0000  target 0.810  bitter 0.221
   EDEEQ   percentile 1.0000  target 0.808  bitter 0.266
pea_storage: 16919 candidates -> 3000 deep-scored (top by fast score) -> 2493 eligible after deep scoring
   EDEEE   percentile 1.0000  target 0.828  bitter 0.269
   EGEEE   percentile 1.0000  target 0.825  bitter 0.338
   DDEEE   percentile 1.0000  target 0.821  bitter 0.245
   EEEDE   percentile 1.0000  target 0.820  bitter 0.282
   EEDEE   percentile 1.0000  target 0.820  bitter 0.270
   DEDEE   percentile 1.0000  target 0.816  bitter 0.223
   EDEEQ   percentile 1.0000  target 0.808  bitter 0.266
   DEEDLR  percentile 1.0000  target 0.806  bitter 0.348
```

What it shows:
- The highest-scoring candidates are Glu / Asp-rich peptides (at least two thirds of the residues are E or D). Many sit at the 100th percentile, so the percentile cannot separate them; the raw target score can.
- Their predicted bitterness is 0.22 to 0.34, so the platform's composite rank, which penalises bitterness, does not put most of them in its reported top 25. The two six-peptide picks that come from the reported list are DDEDE (soy, 100th percentile) and DDEE (pea, 99.9th).
- "Highest scored" therefore depends on the definition. `results/validation_trio_seed.csv` uses: the highest calibrated percentile among the platform's reported peptides that are new predictions.
- The scan covers the top 3,000 by fast score per source, not every candidate (19,264 soy and 16,919 pea were enumerated); a candidate ranked below 3,000 by the fast score was not deep-scored.
