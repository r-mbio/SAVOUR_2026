"""
Candidate generation and enzyme-release analysis.

Two modes:
  window  — every sub-sequence of min..max residues of every protein (the complete peptide
            universe). Each candidate is annotated with the proteases that can release it
            *exactly* (cleavable flanks, <= N internal missed sites).
  digest  — only peptides produced by single-enzyme digests (used when the window universe
            would be too large).
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from modules.hydrolysis.hydrolysis_engine import (
    _APN_RESIDUES, _CPA_RESIDUES, _CPB_RESIDUES, _cleavage_positions, _parse_fasta, cleave_sequence,
)
from modules.hydrolysis.protease_rules import ProteaseRule, get_protease, load_protease_registry

MAX_OCCURRENCES = 5


@dataclass
class Candidate:
    sequence: str
    occurrences: List[Tuple[str, int, int]] = field(default_factory=list)  # (parent, start, end)
    releasing: Dict[str, int] = field(default_factory=dict)                # enzyme -> internal missed sites
    cascades: Dict[str, int] = field(default_factory=dict)                 # "endo→exo[+exo]" -> internal missed sites
    direct: bool = False                                                   # supplied as a peptide, not derived


def parse_proteins(fasta_sequences: Sequence[str]) -> List[Tuple[str, str]]:
    """All (name, sequence) entries, de-duplicated by name (suffix added if repeated)."""
    out: List[Tuple[str, str]] = []
    seen: Dict[str, int] = {}
    for text in fasta_sequences:
        for name, seq in _parse_fasta(text):
            if not seq:
                continue
            n = seen.get(name, 0)
            seen[name] = n + 1
            out.append((name if n == 0 else f"{name}_{n+1}", seq))
    return out


def default_endoproteases() -> List[str]:
    """Food-grade endoproteases from the registry (pure enzymes, known specificity)."""
    return [eid for eid, r in load_protease_registry().items()
            if not r.is_modifier and not r.is_exopeptidase and r.food_grade]


def resolve_enzymes(requested: Optional[Sequence[str]]) -> List[ProteaseRule]:
    ids = list(requested) if requested else default_endoproteases()
    rules: List[ProteaseRule] = []
    for eid in dict.fromkeys(ids):
        rule = get_protease(eid)  # raises a clear ValueError for unknown ids
        if rule.is_modifier or rule.is_exopeptidase:
            raise ValueError(f"'{eid}' is not an endoprotease; list endoproteases in `enzymes` "
                             "(exopeptidases/modifiers are chosen by the process search).")
        rules.append(rule)
    return rules


def estimate_window_count(proteins: Sequence[Tuple[str, str]], min_len: int, max_len: int) -> int:
    total = 0
    for _, seq in proteins:
        for L in range(min_len, max_len + 1):
            total += max(0, len(seq) - L + 1)
    return total


def _release_info(cuts: set, n: int, s: int, e: int, max_missed: int) -> Optional[int]:
    """Internal missed-site count if the exact window [s, e) is released, else None."""
    if s > 0 and (s - 1) not in cuts:
        return None
    if e < n and (e - 1) not in cuts:
        return None
    missed = sum(1 for p in range(s, e - 1) if p in cuts)
    return missed if missed <= max_missed else None


def build_candidates(
    proteins: Sequence[Tuple[str, str]],
    enzymes: Sequence[ProteaseRule],
    min_len: int,
    max_len: int,
    max_missed: int,
    direct_peptides: Sequence[str] = (),
    max_universe: int = 400_000,
    mode: str = "auto",
) -> Tuple[Dict[str, Candidate], str]:
    """Return ({sequence: Candidate}, mode_used)."""
    if mode == "auto":
        mode = "window" if estimate_window_count(proteins, min_len, max_len) <= max_universe else "digest"

    cands: Dict[str, Candidate] = {}

    def _add(seq: str, parent: str, s: int, e: int) -> Candidate:
        c = cands.get(seq)
        if c is None:
            c = cands[seq] = Candidate(sequence=seq)
        if len(c.occurrences) < MAX_OCCURRENCES:
            c.occurrences.append((parent, s, e))
        return c

    cut_cache: Dict[Tuple[int, str], set] = {}

    def _cuts(pi: int, rule: ProteaseRule) -> set:
        key = (pi, rule.id)
        if key not in cut_cache:
            cut_cache[key] = set(_cleavage_positions(proteins[pi][1], rule))
        return cut_cache[key]

    if mode == "window":
        for pi, (name, seq) in enumerate(proteins):
            n = len(seq)
            for L in range(min_len, max_len + 1):
                for s in range(0, n - L + 1):
                    _add(seq[s:s + L], name, s, s + L)
    elif mode == "digest":
        for pi, (name, seq) in enumerate(proteins):
            for rule in enzymes:
                for rp in cleave_sequence(seq, name, rule, missed_cleavages=max_missed,
                                          min_len=min_len, max_len=max_len):
                    _add(rp.sequence, name, rp.start, rp.end)
    else:
        raise ValueError(f"Unknown candidate mode '{mode}'")

    # Release analysis: only the first few occurrences are examined (any one suffices)
    for c in cands.values():
        for (parent, s, e) in c.occurrences:
            pi = next(i for i, (nm, _) in enumerate(proteins) if nm == parent)
            n = len(proteins[pi][1])
            for rule in enzymes:
                missed = _release_info(_cuts(pi, rule), n, s, e, max_missed)
                if missed is not None and (rule.id not in c.releasing or missed < c.releasing[rule.id]):
                    c.releasing[rule.id] = missed

    for raw in direct_peptides:
        seq = "".join(ch for ch in raw.strip().upper() if ch.isalpha())
        if min_len <= len(seq) <= max_len and seq.isalpha():
            c = _add(seq, "direct_input", 0, len(seq))
            c.direct = True
    return cands, mode


def cascade_releases(
    cand: Candidate,
    proteins: Sequence[Tuple[str, str]],
    rules: Sequence[ProteaseRule],
    max_missed: int,
    max_trim: int = 3,
    _cut_cache: Dict[Tuple[int, str], set] | None = None,
) -> Dict[str, int]:
    """Endo -> exopeptidase routes: the peptide is a trimmed form of a longer fragment that an
    endoprotease releases (aminopeptidase N removes hydrophobic N-terminal residues, carboxypeptidase
    A / B remove hydrophobic / basic C-terminal residues, with the same Pro-resistance rules as the
    simulator). Returns {"endo→exo[+exo]": internal missed sites}."""
    cache = _cut_cache if _cut_cache is not None else {}
    out: Dict[str, int] = {}
    names = {i: nm for i, (nm, _) in enumerate(proteins)}
    index = {nm: i for i, nm in names.items()}
    for (parent, s, e) in cand.occurrences:
        pi = index.get(parent)
        if pi is None:
            continue
        seq = proteins[pi][1]
        n = len(seq)
        for rule in rules:
            key = (pi, rule.id)
            if key not in cache:
                cache[key] = set(_cleavage_positions(seq, rule))
            cuts = cache[key]
            for k in range(0, max_trim + 1):                       # N-terminal extension (APN)
                s2 = s - k
                if s2 < 0 or (k and not all(seq[j] in _APN_RESIDUES and seq[j + 1] != "P" for j in range(s2, s))):
                    continue
                for cset, cname in ((None, None), (_CPA_RESIDUES, "carboxypeptidase_a"), (_CPB_RESIDUES, "carboxypeptidase_b")):
                    for m in (range(0, 1) if cset is None else range(1, max_trim + 1)):
                        e2 = e + m
                        if e2 > n:
                            break
                        if m and not all(seq[j] in cset and seq[j - 1] != "P" for j in range(e, e2)):
                            break
                        if k == 0 and m == 0:
                            continue                                # that is the direct (single-enzyme) case
                        missed = _release_info(cuts, n, s2, e2, max_missed)
                        if missed is None:
                            continue
                        exos = (["aminopeptidase_n"] if k else []) + ([cname] if m else [])
                        label = f"{rule.id}→{'+'.join(exos)}"
                        if label not in out or missed < out[label]:
                            out[label] = missed
    cand.cascades = out
    return out
