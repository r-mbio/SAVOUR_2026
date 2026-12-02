"""Mixture-level taste: every component set against its threshold, with nucleotide synergy.

For one product dosed into a food, the scorer returns (per uncertain world, because thresholds are sampled):
  umami_units   Yamaguchi equivalent umami concentration of the mixture divided by the MSG threshold (1 = at threshold)
  bitter_units  sum over bitter free amino acids and bitter peptides of concentration / threshold
  salt_units    NaCl / its threshold
  kokumi_units  sum over kokumi-active peptides of concentration / effective level
  sweet_units   free sweet amino acids
plus an ablation of where the umami comes from (glutamate alone, + aspartate, + peptides, + nucleotides).

Peptides enter weighted by the platform's per-peptide class score (a probability-like number from the rule/ML layers), so a
well-scoring peptide that is present far below its threshold contributes almost nothing, which is the point of the module.
Thresholds are priors (thresholds.py); the within-taste additivity (concentration/threshold summed) and the Yamaguchi synergy are
the only interactions modelled. Cross-taste effects (salt-umami, bitter masking) are not: recent work finds little cross-taste
enhancement in simple aqueous mixtures, and this module does not claim otherwise.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional

import numpy as np

from modules.mixture import thresholds as T
from modules.nucleotides.model import SYNERGY_CONSTANT, NUCLEOTIDE_RELATIVE
from modules.mixture.release import peptide_mass


@dataclass
class Recipe:
    protein_g: float = 50.0                                          # g protein per 100 g product dry matter
    faa_per_100g_protein: Dict[str, float] = field(default_factory=dict)
    peptides_per_100g_protein: Dict[str, float] = field(default_factory=dict)
    free_aa_g: Dict[str, float] = field(default_factory=dict)        # free amino acids already in the product, g per 100 g DM
    gmp: object = 0.0                                                # g per 100 g DM (float or array over worlds)
    imp: object = 0.0
    amp: object = 0.0
    nacl_g: float = 0.0                                              # g NaCl per 100 g product DM
    inclusion_pct: float = 1.0                                       # g product DM per 100 g food
    added_nacl_pct: float = 0.0                                      # g NaCl per 100 g food


_SCORE_CACHE: Dict[str, Dict[str, float]] = {}


def peptide_class_scores(seq: str) -> Dict[str, float]:
    """Activity weights (0-1) of a peptide for umami, kokumi and bitter taste.

    A rule score is not a probability: most random peptides score 0.2-0.4, so summing raw scores over thousands of peptides
    would credit taste that is not there. Each score is therefore converted to its percentile among random protein fragments
    of the same length (the discovery pipeline's background distribution), and only the top 10 % count: weight =
    clip((percentile - 0.90) / 0.10, 0, 1). The cut-off is a choice (A), not a measured value; without the background file the
    raw score is used with the same rule on its own scale."""
    if seq not in _SCORE_CACHE:
        from modules.discovery import scoring, background
        s = scoring.fast_score(seq)
        L = len(seq)
        pu = background.target_percentile({"umami": 1.0}, L, float(s.axes.get("umami", 0.0)))
        pk = background.target_percentile({"kokumi": 1.0}, L, float(s.axes.get("kokumi", 0.0)))
        pb = background.bitter_percentile(L, float(s.bitter))
        w = lambda p, raw: float(np.clip(((p if p is not None else raw) - 0.90) / 0.10, 0.0, 1.0))
        _SCORE_CACHE[seq] = {"umami": w(pu, float(s.axes.get("umami", 0.0))), "kokumi": w(pk, float(s.axes.get("kokumi", 0.0))),
                             "bitter": w(pb, float(s.bitter))}
    return _SCORE_CACHE[seq]


def _food_g(per100_dm, r: Recipe):
    """g per 100 g food from g per 100 g product DM."""
    return np.asarray(per100_dm, dtype=float) * r.inclusion_pct / 100.0


def summarise(r: Recipe, top_peptides: int = 1500) -> Dict[str, object]:
    """Threshold-free summary of a recipe: amounts per 100 g food, with peptide class scores already applied. Threshold sampling
    is separate (units()), so the same summary can be re-scored under many worlds cheaply."""
    k = r.protein_g / 100.0                                          # per 100 g protein -> per 100 g product DM
    faa = {a: _food_g(g * k, r) for a, g in r.faa_per_100g_protein.items()}
    for a, g in r.free_aa_g.items():
        faa[a] = faa.get(a, 0.0) + _food_g(g, r)
    pu = pb = pk = 0.0
    items = sorted(r.peptides_per_100g_protein.items(), key=lambda x: -x[1])[:top_peptides]
    for seq, g in items:
        sc = peptide_class_scores(seq)
        gf = _food_g(g * k, r)
        mM = gf * 10.0 / peptide_mass(seq) * 1000.0
        pu = pu + sc["umami"] * mM
        pb = pb + sc["bitter"] * mM
        pk = pk + sc["kokumi"] * gf
    return {"glu_msg": faa.get("E", 0.0) * T.GLU_TO_MSG, "asp_msg": faa.get("D", 0.0) * T.RUC_ASP * T.GLU_TO_MSG,
            "bitter_aa_mM": sum(w * _food_g_to_mM(faa.get(a, 0.0), a) for a, w in T.BITTER_AA.items()),
            "sweet_aa_mM": sum(w * _food_g_to_mM(faa.get(a, 0.0), a) for a, w in T.SWEET_AA.items()),
            "pep_umami_mM": pu, "pep_bitter_mM": pb, "pep_kokumi_g": pk,
            "imp": _food_g(r.imp, r), "gmp": _food_g(r.gmp, r), "amp": _food_g(r.amp, r),
            "nacl": _food_g(r.nacl_g, r) + r.added_nacl_pct}


def units(sm: Dict[str, object], th: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """Taste units of a summarised recipe under sampled thresholds (arrays broadcast over worlds)."""
    pep_u = sm["pep_umami_mM"] / th["pep_umami_mM"]
    pep_msg_eq = pep_u * th["msg"]                                   # peptide umami expressed as MSG-equivalent g/100 g
    a_aa = sm["glu_msg"] + sm["asp_msg"]
    a_all = a_aa + pep_msg_eq
    b_nuc = NUCLEOTIDE_RELATIVE["IMP"] * sm["imp"] + NUCLEOTIDE_RELATIVE["GMP"] * sm["gmp"] + NUCLEOTIDE_RELATIVE["AMP"] * sm["amp"]
    # the Yamaguchi constant refers to IMP at its threshold; the nucleotide term is scaled by the sampled IMP threshold relative to its mode
    b_eff = b_nuc * (T.THRESHOLDS["imp"][1] / th["imp"])
    euc = a_all + SYNERGY_CONSTANT * a_all * b_eff
    out = {
        "umami_units": euc / th["msg"],
        "bitter_units": sm["bitter_aa_mM"] / th["bitter_aa_mM"] + sm["pep_bitter_mM"] / th["pep_bitter_mM"],
        "salt_units": sm["nacl"] / th["nacl"],
        "kokumi_units": sm["pep_kokumi_g"] / th["kokumi_pep"],
        "sweet_units": sm["sweet_aa_mM"] / th["sweet_aa_mM"],
        "euc_g100": euc,
        "umami_glu_only": sm["glu_msg"] / th["msg"],
        "umami_with_asp": a_aa / th["msg"],
        "umami_with_peptides": a_all / th["msg"],
        "umami_peptide_part": pep_msg_eq / th["msg"],
        "nucleotide_fold": 1.0 + SYNERGY_CONSTANT * b_eff * np.where(a_all > 0, 1.0, 0.0),
        "peptide_umami_units": pep_u, "peptide_bitter_units": sm["pep_bitter_mM"] / th["pep_bitter_mM"],
    }
    n_ = max(np.size(v) for v in out.values())
    return {k_: np.broadcast_to(np.asarray(v, dtype=float), (n_,)).copy() for k_, v in out.items()}


def score_mixture(r: Recipe, th: Optional[Dict[str, np.ndarray]] = None, n: int = 300, seed: int = 0, top_peptides: int = 1500) -> Dict[str, np.ndarray]:
    th = th if th is not None else T.sample_thresholds(n, seed)
    return units(summarise(r, top_peptides), th)


def _food_g_to_mM(g_per_100g, aa: str):
    return np.asarray(g_per_100g, dtype=float) * 10.0 / T.AA_MW[aa] * 1000.0
