# Pocket-fit screen (docking) and sequence-compatibility score

Two different things were once called "docking score". They are now separate.

## 1. Pocket-fit screen (GNINA): supporting evidence for shortlisted peptides
For each peptide the AI models shortlist, GNINA docks it into the receptor pocket (`modules/docking/pocket_support.py`). The report
states, per peptide and pocket:
- whether a pose was found inside the pocket;
- whether the GNINA affinity is within the range of known active peptides of the same length class (no weaker than the weakest 10 % of
  the actives in `data/docking/active_reference.json`, built by `scripts/build_docking_active_reference.py`);
- the share of random food-protein fragments that also reach that range (the base rate, always shown).

What it does **not** say: that the peptide binds or activates the receptor. In our enrichment tests GNINA affinity did not separate known
taste-active from length-matched control peptides (AUC 0.48-0.63 across four scoring functions; paper_peptides Table 7 and Table S14), so the
screen does not rank peptides and carries no weight in the ranking score. The reported base rate is high (most random fragments also reach the range),
which is the honest reading of how little "in range" shows.

API: `modules.docking.pocket_support.support_from_gnina(receptor, peptide, result)`; the text appears in `DockingHit.details["pocket_support"]`
and in the discovery report (receptor-evidence section).

GNINA affinity follows peptide size and hydrophobicity, not taste. In a check on two peptides (acidic ELDEK, hydrophobic LLPFF) the strongest
docking affinity was in the bitter pocket for ELDEK and in the umami pocket for LLPFF. So the screen is never used to compare pockets with each
other; that comparison is the rule-based profile below.

## 2. Sequence-compatibility score (rule-based) and the taste profile
The 0-1 score that was called the pharmacophore or docking score is computed from the sequence (length, hydrophobic and acidic content, receptor-specific rules).
It is not a docked pose. Its rules were written with knowledge of the taste literature, so it is a heuristic.
The report shows a one-line profile per peptide (kokumi, umami and bitter scores, and whether the peptide favours kokumi/umami over bitter, leans bitter, or has no clear preference), from `compatibility_profile` in `modules/docking/pocket_support.py`.
`scripts/sequence_compatibility_eval.py` tests it on peptides not used to choose its weight (results/analysis/sequence_compatibility_eval.json);
this is not an independent validation of the rules.

## Weight in the optimiser
`core.constants.POCKET_FIT_WEIGHT` is **0 by default**: docking is informational and does not change the objective. All four tests
(GNINA under four scoring functions, GNINA into an experimental human sweet structure, Boltz-2 co-folding) gave about chance on known actives
against length-matched controls, and the rule-based receptor score is weak for bitter. To switch it on deliberately set the environment
variable `SAVOUR_POCKET_FIT_WEIGHT` between 0 and 1 (1 = the earlier full weight). Decision recorded 2026-11-22; the earlier default was 0.25.
