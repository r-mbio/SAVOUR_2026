"""Hard-constraint filtering, redundancy removal and Pareto analysis."""
from __future__ import annotations
from collections import Counter, defaultdict
from typing import Callable, Dict, List, Sequence, Tuple

from core.discovery_schemas import DiscoveryConstraints


def violated_constraint(
    *,
    length: int, mw: float, target: float, bitter: float, hard_bitter: bool,
    off: float, tox: float, allergen: bool, confidence: float, n_releasing: int,
    known_labels: Sequence[str], c: DiscoveryConstraints,
    percentile: float | None = None,
    bitter_percentile: float | None = None,
    literature_supports_target: bool = False,
) -> str | None:
    """First hard constraint the peptide violates, or None if it passes. Order matters:
    safety first, so the exclusion summary reports the most serious reason."""
    if c.exclude_known_bitter and "bitter" in known_labels:
        return "reported bitter in literature"
    if tox >= c.max_toxicity_risk and tox > 0:
        return "toxicity heuristic flag"
    if c.exclude_allergen_matches and allergen:
        return "allergen seed-motif match"
    # A curated literature record for the target taste (and none for bitter) earns the benefit of the
    # doubt up to the classifier's own decision threshold: the models are imperfect on short peptides
    # (e.g. Glu-Glu is a reported umami peptide that the bitter model scores 0.66).
    bitter_limit = max(c.max_bitter, LITERATURE_BITTER_BENEFIT) if literature_supports_target else c.max_bitter
    if bitter > bitter_limit or hard_bitter:
        return "too bitter"
    if (bitter_percentile is not None and bitter_percentile > c.max_bitter_percentile
            and not literature_supports_target):
        return "bitterer than most random protein fragments"
    # `off` already includes bitterness, so the off-flavour limit never undercuts the bitter limit in force
    if off > max(c.max_off_flavour, bitter_limit):
        return "off-flavour risk"
    if not (c.min_length <= length <= c.max_length):
        return "length outside range"
    if c.max_mw_da is not None and mw > c.max_mw_da:
        return "molecular weight above limit"
    if confidence < c.min_confidence:
        return "model confidence below minimum"
    if c.require_releasable and n_releasing == 0:
        return "not releasable by any listed enzyme"
    if target < c.min_target_score:
        return "target taste score below minimum"
    if percentile is not None and percentile < c.min_background_percentile:
        return "not distinguishable from random protein fragments"
    return None


LITERATURE_BITTER_BENEFIT = 0.45      # = the bitter decision threshold in score_peptide() units


class ExclusionLog:
    def __init__(self, max_examples: int = 4):
        self._counts: Counter = Counter()
        self._examples: Dict[str, List[str]] = defaultdict(list)
        self._max = max_examples

    def add(self, reason: str, example: str) -> None:
        self._counts[reason] += 1
        if len(self._examples[reason]) < self._max:
            self._examples[reason].append(example)

    def summary(self) -> List[Tuple[str, int, List[str]]]:
        return [(r, n, self._examples[r]) for r, n in self._counts.most_common()]


def remove_redundant(ranked: List, key: Callable[[object], str], max_len_diff: int = 2) -> List:
    """Drop a candidate that is a sub-/super-sequence of an already kept, better-ranked one
    with a length difference of at most `max_len_diff` (near-duplicates of the same motif)."""
    kept: List = []
    for item in ranked:
        s = key(item)
        dup = False
        for k in kept:
            ks = key(k)
            if abs(len(ks) - len(s)) <= max_len_diff and (s in ks or ks in s):
                dup = True
                break
        if not dup:
            kept.append(item)
    return kept


def pareto_flags(points: List[Tuple[float, float, float]]) -> List[bool]:
    """Non-dominated flags for (maximise target, minimise off-flavour, minimise toxicity)."""
    n = len(points)
    flags = [True] * n
    for i in range(n):
        ti, oi, xi = points[i]
        for j in range(n):
            if i == j:
                continue
            tj, oj, xj = points[j]
            if tj >= ti and oj <= oi and xj <= xi and (tj > ti or oj < oi or xj < xi):
                flags[i] = False
                break
    return flags
