"""Biomass feedstocks: RNA content and any prior overrides. RNA contents are literature ranges or assumptions
(evidence tag in the note) and should be replaced with a measured value (e.g. HPLC after alkaline hydrolysis)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional, Tuple


@dataclass(frozen=True)
class Biomass:
    key: str
    label: str
    rna_dm: Tuple[float, float, float]        # g RNA per 100 g dry matter: low, mode, high
    note: str
    overrides: Dict[str, Tuple[float, float, float]] = field(default_factory=dict)
    free_glu_range: Optional[Tuple[float, float, float]] = None   # low, mode, high of that (g/100 g DM)
    free_glu_dm: Optional[float] = None       # g free glutamate already in 100 g dry matter (assumption unless measured); None = use the caller's value


BIOMASS: Dict[str, Biomass] = {b.key: b for b in [
    Biomass("yeast", "Baker's / torula yeast (S. cerevisiae, Candida utilis)", (7.0, 9.5, 12.0),
            "L: yeast RNA 7-12 % of dry matter (patent examples: 8.7 % in an S. cerevisiae autolysate)"),
    Biomass("fungal", "Filamentous fungal biomass (mycoprotein-type)", (5.0, 8.0, 12.0),
            "Q: mycoprotein RNA is about 8-10 % of dry matter before any RNA-reduction heat step; low evidence here"),
    Biomass("bacterial", "Bacterial single-cell protein", (10.0, 14.0, 18.0),
            "Q: bacterial biomass is richer in RNA than yeast, which is the main reason it needs an RNA-reduction step"),
    Biomass("spent_yeast", "Spent brewer's yeast (surplus yeast slurry from the fermenter, debittered and dried)", (8.0, 11.5, 15.0),
            "Q: about 10-15 % RNA in spent brewer's yeast (patent statement, second-hand); the cells are often aged, so more of the endogenous phosphatase may be active than in fresh baker's yeast "
            "(A: raised phosphatase prior); hop bitter acids need a debittering step first, which is not modelled",
            overrides={"ph_endog": (0.10, 0.30, 0.70)}),
    Biomass("mushroom", "Edible mushroom (e.g. Lentinula edodes, dried)", (0.6, 1.5, 3.5),
            "Q: low RNA (revised 2026-10-30 from 1-4; no measured shiitake RNA content found; total RNA extracted from fresh fruiting body was 130-225 ug/g, a lower bound, and about 0.6 g/100 g DM of nucleotides forms during natural drying); shiitake drying/rehydration forms 5'-GMP by endogenous RNase, a different mechanism. Free glutamate is the main umami source "
            "(L: 2.4-3.3 mg/g in Zhang 2021 Foods 10:2836, 2.0-3.9 mg/g in a 2020 Sci Rep rice-straw study; basis assumed dry weight)",
            free_glu_dm=0.30, free_glu_range=(0.20, 0.30, 0.39)),
    Biomass("plant_seed", "Plant seed / legume flour", (0.5, 1.2, 2.5),
            "A: low RNA; a nucleotide route is unlikely to pay unless nucleotides are added from another source"),
]}
