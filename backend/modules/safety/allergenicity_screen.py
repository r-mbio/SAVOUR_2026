"""
SAVOUR — Allergenicity Screening

Primary screen (when models/safety/allergen_6mers.npz exists): contiguous 6-residue identity to
known allergens, the FAO/WHO sequence-similarity criterion, using 6-mers mined from AlgPred2
allergen proteins minus 6-mers that also occur in non-allergens (see learned_safety).
Peptides shorter than 6 residues cannot satisfy the criterion and are reported as not screened.

Fallback: the small seed-motif list in core.safety_limits (placeholder; used when the table is
missing and always alongside it).

This flags a hazard to assess; it is NOT a substitute for AllergenOnline / clinical testing.
"""
from __future__ import annotations
from typing import Dict, List
from core.safety_limits import ALLERGEN_SEED_MOTIFS, ALLERGEN_MATCH_MIN_LENGTH
from modules.safety import learned_safety


def screen_allergenicity(sequence: str) -> Dict:
    seq = sequence.upper()
    matches: List[str] = []
    method = "seed_motifs"
    screened = len(seq) >= ALLERGEN_MATCH_MIN_LENGTH
    hits = learned_safety.allergen_6mer_hits(seq) if len(seq) >= 6 else []
    if hits is not None:
        method = "allergen_6mer_table+seed_motifs"
        matches.extend(hits)
    for motif in ALLERGEN_SEED_MOTIFS:
        m = motif.upper()
        if len(m) >= ALLERGEN_MATCH_MIN_LENGTH and m in seq and motif not in matches:
            matches.append(motif)
    flag = len(matches) > 0
    return {
        "flag": flag,
        "matched_motifs": matches,
        "screened": screened,
        "method": method,
        "reason": (f"Shares {len(matches)} contiguous allergen 6-mer(s): {matches}" if matches
                   else ("No allergen 6-mer match" if screened
                         else "Too short (<6 aa) for the FAO/WHO 6-mer criterion; not screened")),
        "note": (
            "Sequence identity indicates a hazard to be assessed, NOT IgE reactivity. Does NOT replace "
            "AllergenOnline COMPARE analysis, EFSA allergenicity assessment, or clinical testing."
        ),
    }
