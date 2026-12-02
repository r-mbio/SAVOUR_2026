"""One chain, one uncertainty budget: raw material -> process -> hydrolysate and nucleotides -> taste of the dosed product.

Uncertain inputs are split into groups (the RNA process, the protein digestion, the product composition, the taste thresholds;
for grass also the upstream clean-up). Every group is sampled independently, outputs are computed for all worlds at once,
and a group-level Sobol analysis (Saltelli sampling, Jansen/Saltelli estimators) says which group the uncertainty in each
output comes from. That is the answer to "what should be measured first", at the level of the whole chain.

The digestion group is a library of M pre-computed digests (each at one draw of degree of hydrolysis, denaturation,
exopeptidase share and background cleavage), indexed per world, because a digest costs far more than the rest.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from modules.mixture import thresholds as T
from modules.mixture.mixture import Recipe, summarise, units
from modules.mixture.release import digest_proteins
from modules.nucleotides import priors as NP
from modules.nucleotides.model import Plan, simulate as nuc_simulate
from modules.nucleotides.profiles import BIOMASS

DATA = Path(__file__).resolve().parents[2] / "data" / "proteins"
DIGEST_KEYS = ("glu_msg", "asp_msg", "bitter_aa_mM", "sweet_aa_mM", "pep_umami_mM", "pep_bitter_mM", "pep_kokumi_g")


def _tri(rng, n, a, c, b):
    u = (rng.permutation(n) + rng.random(n)) / n
    return NP._inv_tri(u, a, c, b)


def read_fasta(path: Path) -> Dict[str, str]:
    out: Dict[str, List[str]] = {}
    name = None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


# ---- digestion library ------------------------------------------------------------------------------------------------------
DIGEST_PRIORS = {"dh": (0.12, 0.25, 0.38), "denatured": (0.6, 0.9, 1.0), "exo": (0.0, 0.10, 0.30), "background": (0.01, 0.02, 0.05)}


def build_library(proteins: Dict[str, Tuple[str, Optional[str]]], mass_share: Dict[str, float], enzymes: Sequence[str], m: int = 12, seed: int = 0,
                  protein_g: float = 50.0, inclusion_pct: float = 1.0, lmax: int = 12, priors: Optional[Dict[str, Tuple[float, float, float]]] = None) -> Dict[str, np.ndarray]:
    """m digests at sampled digestion parameters, summarised per 100 g food (at `protein_g` g protein per 100 g DM, `inclusion_pct`)."""
    pri = {**DIGEST_PRIORS, **(priors or {})}
    rng = np.random.default_rng(seed)
    draws = {k: _tri(rng, m, *v) for k, v in pri.items()}
    rows = []
    for i in range(m):
        d = digest_proteins(proteins, mass_share, list(enzymes), float(draws["dh"][i]), float(draws["denatured"][i]), float(draws["background"][i]),
                            float(draws["exo"][i]), lmax=lmax)
        sm = summarise(Recipe(protein_g=protein_g, faa_per_100g_protein=d.faa, peptides_per_100g_protein=d.peptides, inclusion_pct=inclusion_pct))
        rows.append({k: float(sm[k]) for k in DIGEST_KEYS})
    lib = {k: np.array([r[k] for r in rows]) for k in DIGEST_KEYS}
    lib.update({"_" + k: v for k, v in draws.items()})
    return lib


# ---- generic chain ------------------------------------------------------------------------------------------------------
@dataclass
class Chain:
    name: str
    groups: Dict[str, Callable[[int, int], Dict[str, np.ndarray]]]       # group name -> sampler(n, seed) -> arrays
    evaluate: Callable[[Dict[str, Dict[str, np.ndarray]]], Dict[str, np.ndarray]]
    notes: List[str] = field(default_factory=list)

    def draw(self, n: int, seed: int) -> Dict[str, Dict[str, np.ndarray]]:
        return {g: f(n, seed * 1009 + 17 * i + 1) for i, (g, f) in enumerate(self.groups.items())}

    def run(self, n: int = 600, seed: int = 0) -> Dict[str, np.ndarray]:
        return self.evaluate(self.draw(n, seed))


def group_sobol(chain: Chain, metrics: Sequence[str], n: int = 800, seed: int = 0, transform: Optional[Dict[str, Callable]] = None) -> Dict[str, Dict[str, Tuple[float, float]]]:
    """First-order and total Sobol index of each input group for each metric (Saltelli sampling over groups)."""
    A, B = chain.draw(n, seed), chain.draw(n, seed + 100003)
    fA, fB = chain.evaluate(A), chain.evaluate(B)
    fAB = {}
    for g in chain.groups:
        mixed = {k: (B[k] if k == g else A[k]) for k in chain.groups}
        fAB[g] = chain.evaluate(mixed)
    res: Dict[str, Dict[str, Tuple[float, float]]] = {}
    for m in metrics:
        tf = (transform or {}).get(m, lambda x: x)
        a, b = tf(fA[m]), tf(fB[m])
        var = np.var(np.concatenate([a, b]))
        res[m] = {}
        for g in chain.groups:
            ab = tf(fAB[g][m])
            s1 = np.mean(b * (ab - a)) / var if var > 0 else 0.0
            st = 0.5 * np.mean((a - ab) ** 2) / var if var > 0 else 0.0
            res[m][g] = (float(np.clip(s1, -0.05, 1.0)), float(np.clip(st, 0.0, 1.0)))
    return res


def quantiles(x: np.ndarray) -> Dict[str, float]:
    return {"p10": float(np.percentile(x, 10)), "p50": float(np.median(x)), "p90": float(np.percentile(x, 90))}


# ---- yeast chain ----------------------------------------------------------------------------------------------------------------
def yeast_proteins(n_proteins: int = 600, seed: int = 0) -> Tuple[Dict[str, Tuple[str, Optional[str]]], Dict[str, float]]:
    seqs = read_fasta(DATA / "yeast.fasta")
    rng = np.random.default_rng(seed)
    keys = sorted(seqs)
    pick = [keys[i] for i in rng.choice(len(keys), size=min(n_proteins, len(keys)), replace=False)]
    return {k: (seqs[k], None) for k in pick}, {k: 1.0 for k in pick}


def yeast_chain(plan: Optional[Plan], enzymes: Sequence[str] = ("alcalase",), inclusion_pct: float = 1.0, added_nacl_pct: float = 0.5,
                lib: Optional[Dict[str, np.ndarray]] = None, m_lib: int = 12, seed: int = 0, biomass_key: str = "yeast") -> Chain:
    """Yeast to a dosed savoury ingredient. plan=None means no RNA processing (protein hydrolysis only; the RNA stays intact and tasteless)."""
    bio = BIOMASS[biomass_key]
    if lib is None:
        prot, share = yeast_proteins(seed=seed)
        lib = build_library(prot, share, enzymes, m_lib, seed, protein_g=50.0, inclusion_pct=inclusion_pct)
    m = len(lib["glu_msg"])

    def g_rna(n, s):
        if plan is None:
            z = np.zeros(n)
            return {"imp": z, "gmp": z.copy(), "amp": z.copy()}
        r = nuc_simulate(bio, [plan], n=n, seed=s)
        return {"imp": r["imp"][0], "gmp": r["gmp"][0], "amp": r["amp"][0]}

    def g_dig(n, s):
        return {"idx": np.random.default_rng(s).integers(0, m, n)}

    def g_comp(n, s):
        rng = np.random.default_rng(s)
        return {"protein_g": _tri(rng, n, 40.0, 48.0, 55.0), "nacl_g": _tri(rng, n, 0.0, 3.0, 8.0)}

    def g_thr(n, s):
        return T.sample_thresholds(n, s)

    def ev(d):
        idx = d["digestion"]["idx"]
        scale = d["composition"]["protein_g"] / 50.0
        f = inclusion_pct / 100.0
        sm = {k: lib[k][idx] * scale for k in DIGEST_KEYS}
        sm.update({"imp": d["rna_process"]["imp"] * f, "gmp": d["rna_process"]["gmp"] * f, "amp": d["rna_process"]["amp"] * f,
                   "nacl": d["composition"]["nacl_g"] * f + added_nacl_pct})
        out = units(sm, d["thresholds"])
        out["umami_to_bitter"] = out["umami_units"] / (1.0 + out["bitter_units"])
        return out

    return Chain("yeast", {"rna_process": g_rna, "digestion": g_dig, "composition": g_comp, "thresholds": g_thr}, ev,
                 ["the protein digest is a 600-protein random sample of the yeast proteome with equal mass shares (peptide amounts are a sample; free amino acids are representative)",
                  "free amino acids and glutamine already in the cell are not counted", "no cross-taste interactions"])


# ---- grass chain ----------------------------------------------------------------------------------------------------------------
LEAF_WEIGHTS = {"RBL_LOLPR": 0.32, "RBS1_WHEAT": 0.08, "A0A096ZGW5": 0.02, "A0A096ZGX7": 0.02, "RBL_VIGUN": 0.08, "RBS_TRIRP": 0.02}


def grass_chain(enzymes: Sequence[str] = ("alcalase",), inclusion_pct: float = 1.0, added_nacl_pct: float = 0.5, m_lib: int = 12, seed: int = 0,
                lib: Optional[Dict[str, np.ndarray]] = None) -> Chain:
    """Pasture grass to a dosed hydrolysate: the best upstream flowsheet, then RuBisCO-core digestion, then taste. Also returns colour and yield."""
    from modules.upstream.model import simulate as up_simulate
    from modules.upstream.profiles import PROFILES
    from modules.upstream.search import enumerate_flowsheets, draw as up_draw
    import json
    prof = PROFILES["grass_clover"]
    res = json.loads((Path(__file__).resolve().parents[2] / "results/upstream/grass_clover/result.json").read_text())
    fs = next(f for f in enumerate_flowsheets(prof) if f.label() == res["best_quality"]["label"])
    if lib is None:
        seqs = read_fasta(DATA / "leaf_core" / "pasture.fasta")
        prot, share = {}, {}
        for k, s in seqs.items():
            for tag, w in LEAF_WEIGHTS.items():
                if tag in k:
                    prot[k] = (s, None); share[k] = w
        lib = build_library(prot, share, enzymes, m_lib, seed, protein_g=85.0, inclusion_pct=inclusion_pct, lmax=12,
                            priors={"denatured": (0.9, 1.0, 1.0)})
    m = len(lib["glu_msg"])

    def g_up(n, s):
        th = up_draw(prof, n, s)
        r = up_simulate(prof, fs, th)
        return {"protein_g": r["protein_g"], "purity": np.clip(r["purity"], 0.3, 1.0), "L": r["L"], "dE": r["dE"]}

    def g_dig(n, s):
        return {"idx": np.random.default_rng(s).integers(0, m, n)}

    def g_thr(n, s):
        return T.sample_thresholds(n, s)

    def ev(d):
        idx = d["digestion"]["idx"]
        scale = d["upstream"]["purity"] * 100.0 / 85.0
        sm = {k: lib[k][idx] * scale for k in DIGEST_KEYS}
        z = np.zeros_like(scale)
        sm.update({"imp": z, "gmp": z, "amp": z, "nacl": z + added_nacl_pct})
        out = units(sm, d["thresholds"])
        out["umami_to_bitter"] = out["umami_units"] / (1.0 + out["bitter_units"])
        out["L"] = d["upstream"]["L"]
        out["protein_g_per_kg"] = d["upstream"]["protein_g"]
        return out

    return Chain("grass", {"upstream": g_up, "digestion": g_dig, "thresholds": g_thr}, ev,
                 ["digested protein is the RuBisCO core only (about 54 % of leaf protein by weight in the set)", "no nucleotide route for leaf protein (little RNA in pressed juice protein)"])
