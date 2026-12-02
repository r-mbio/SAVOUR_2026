"""
SAVOUR — Pareto Front
Non-dominated sorting for multi-objective optimisation.
"""
from __future__ import annotations
from typing import List, Tuple
from core.schemas import ParetoPoint, ProcessCondition


def is_dominated(a: Tuple[float, float], b: Tuple[float, float]) -> bool:
    """Return True if point a is dominated by point b (b >= a on all objectives)."""
    return b[0] >= a[0] and b[1] >= a[1] and (b[0] > a[0] or b[1] > a[1])


def compute_pareto_front(
    conditions: List[ProcessCondition],
    savoury_scores: List[float],
    safety_scores: List[float],
    bitter_scores: List[float],
) -> List[ParetoPoint]:
    """
    Compute Pareto-optimal set on (savoury_score, safety_score) objectives.
    Higher savoury and higher safety (lower risk) are both desirable.
    """
    n = len(conditions)
    points = []
    for i in range(n):
        dominated = False
        for j in range(n):
            if i == j:
                continue
            if is_dominated(
                (savoury_scores[i], 1.0 - safety_scores[i]),
                (savoury_scores[j], 1.0 - safety_scores[j]),
            ):
                dominated = True
                break
        points.append(ParetoPoint(
            condition=conditions[i],
            savoury_score=round(savoury_scores[i], 3),
            safety_score=round(1.0 - safety_scores[i], 3),
            bitter_score=round(bitter_scores[i], 3),
            is_pareto_optimal=not dominated,
        ))
    return points
