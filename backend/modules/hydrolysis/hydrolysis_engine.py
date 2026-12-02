"""
SAVOUR — Hydrolysis Engine
Deterministic in-silico enzymatic cleavage of protein sequences.
Generates peptide fragments with missed cleavages and abundance heuristics.

V2: Pure enzyme modeling with proper exopeptidase support.
- Endoproteases: cleave internal bonds (Alcalase, Trypsin, Chymotrypsin, Papain, Pepsin)
- Exopeptidases: trim terminal residues (APN, CPA, CPB, Dipeptidase)
- Sequential hydrolysis: Endo first → Exo trimming → Dipeptidase
"""
from __future__ import annotations
import re
from typing import List, Optional, Tuple, Set
from dataclasses import dataclass, field

from modules.hydrolysis.protease_rules import ProteaseRule, get_protease


@dataclass
class RawPeptide:
    sequence: str
    parent_protein: str
    start: int
    end: int
    missed_cleavages: int
    enzyme_id: str
    abundance: float = 1.0


_STD = "ACDEFGHIKLMNPQRSTVWY"
_NONSTD_RUN = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]+")


def _split_segments(raw: str) -> List[str]:
    """Split a raw residue string at every non-standard character (X, B, Z, U, O, '*', gaps).

    Deleting such characters would glue the two flanks together and create peptides that do not
    exist in the protein, so each stretch of standard residues becomes its own segment."""
    return [seg for seg in _NONSTD_RUN.split(raw.upper()) if seg]


def _parse_fasta(fasta_text: str) -> List[Tuple[str, str]]:
    """Parse FASTA text -> list of (header, sequence). A sequence containing non-standard residues
    is returned as several entries (header, header_seg2, ...) so no artificial adjacency is created."""
    raw_entries: List[Tuple[str, str]] = []
    header, parts = None, []
    for line in fasta_text.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                raw_entries.append((header, "".join(parts)))
            tokens = line[1:].split()
            header = tokens[0] if tokens else "protein"
            parts = []
        else:
            parts.append(line)
    if header is not None:
        raw_entries.append((header, "".join(parts)))
    if not raw_entries:                                   # bare sequence without a header
        raw_entries.append(("protein_1", "".join(fasta_text.split())))

    entries: List[Tuple[str, str]] = []
    for name, raw in raw_entries:
        segs = _split_segments(raw)
        for i, seg in enumerate(segs):
            entries.append((name if i == 0 else f"{name}_seg{i + 1}", seg))
    return entries


def _cleavage_positions(sequence: str, rule: ProteaseRule) -> List[int]:
    """Return 0-based positions AFTER which cleavage occurs.

    Most endoproteases (Alcalase, Trypsin, Chymotrypsin, Papain, Pepsin,
    Bromelain) are P1-specific: cleavage_sites lists the residue immediately
    N-terminal to the cut (cut AFTER it). Thermolysin-family neutral
    metalloproteases (Neutrase) are P1'-specific: they cut N-terminal TO
    their target hydrophobic residues (cut BEFORE it) — see Matsubara &
    Feder 1971, MEROPS family M4. cleave_position selects which side is
    checked against cleavage_aa.
    """
    if rule.is_modifier or rule.is_exopeptidase:
        return []
    sites: Set[int] = set()
    cleavage_aa = set(rule.cleavage_sites) - {"broad", "broad_exo"}
    if "broad" in rule.cleavage_sites:
        # broad: cleave after most residues except Pro-blocked
        cleavage_aa = set("ACDEFGHIKLMNQRSTVWY")
    for i, aa in enumerate(sequence[:-1]):
        next_aa = sequence[i + 1]
        if next_aa in rule.forbidden_before:
            continue
        if rule.cleave_position == "P1_prime":
            if next_aa in cleavage_aa:
                sites.add(i)
        else:
            if aa in cleavage_aa:
                sites.add(i)
    return sorted(sites)


# Residues each exopeptidase removes from its terminus (literature-level specificity).
#  - Aminopeptidase N: neutral/hydrophobic N-terminal residues; X-Pro bonds are resistant.
#  - Carboxypeptidase A: C-terminal aromatic/branched-aliphatic residues; Pro-terminal
#    and (Xaa-Pro) penultimate-Pro substrates are resistant, Lys/Arg are not substrates.
#  - Carboxypeptidase B: C-terminal basic residues (Lys/Arg).
_APN_RESIDUES = frozenset("ALFVIMWY")
_CPA_RESIDUES = frozenset("FYWLIVM")
_CPB_RESIDUES = frozenset("KR")


def _exopeptidase_kind(rule: ProteaseRule) -> Optional[str]:
    sites = set(rule.cleavage_sites)
    spec = (rule.specificity or "").lower()
    if "exo_n" in sites or spec.startswith("n_terminal"):
        return "apn"
    if "exo_c" in sites or spec.startswith("c_terminal"):
        return "cpb" if "basic" in spec else "cpa"
    if "dipeptide" in sites or spec == "dipeptide":
        return "dipeptidase"
    return None


def _trim_one(seq: str, kind: str, max_trims: int, min_len: int) -> Tuple[str, int, int]:
    """Return (trimmed_seq, n_removed_from_N, n_removed_from_C)."""
    n_removed = c_removed = 0
    for _ in range(max_trims):
        if len(seq) <= min_len:
            break
        if kind == "apn":
            if seq[0] in _APN_RESIDUES and seq[1] != "P":
                seq, n_removed = seq[1:], n_removed + 1
            else:
                break
        elif kind in ("cpa", "cpb"):
            allowed = _CPA_RESIDUES if kind == "cpa" else _CPB_RESIDUES
            if seq[-1] in allowed and seq[-2] != "P":
                seq, c_removed = seq[:-1], c_removed + 1
            else:
                break
        else:
            break
    return seq, n_removed, c_removed


def _apply_exopeptidase(peptides: List[RawPeptide], rule: ProteaseRule, max_trims: int = 3,
                        min_len: int = 2) -> List[RawPeptide]:
    """
    Apply one exopeptidase to a peptide pool.

    - Aminopeptidase N: strips hydrophobic N-terminal residues (up to max_trims).
    - Carboxypeptidase A / B: strips hydrophobic / basic C-terminal residues.
    - Dipeptidase: hydrolyses dipeptides to free amino acids, which are not peptides
      and therefore leave the peptide pool (they are not scored by the peptide models).

    Unaffected peptides are returned unchanged (same abundance, same enzyme_id).
    Trimmed peptides keep their parent coordinates (start/end are adjusted), and
    peptides that converge to the same sequence are merged with summed abundance.
    """
    if not peptides or rule.is_modifier:
        return peptides
    kind = _exopeptidase_kind(rule)
    if kind is None:
        return peptides

    import copy
    merged: dict = {}
    order: List[str] = []
    for p in peptides:
        if kind == "dipeptidase":
            if len(p.sequence) <= 2:
                continue
            new_p = p
        else:
            seq, n_rm, c_rm = _trim_one(p.sequence, kind, max_trims, min_len)
            if n_rm == 0 and c_rm == 0:
                new_p = p
            else:
                new_p = copy.copy(p)
                new_p.sequence = seq
                new_p.start = p.start + n_rm
                new_p.end = p.end - c_rm
                new_p.enzyme_id = rule.id
        key = new_p.sequence
        if key in merged:
            merged[key].abundance = min(1.0, merged[key].abundance + new_p.abundance)
        else:
            merged[key] = copy.copy(new_p)
            order.append(key)
    return [merged[k] for k in order]


def cleave_sequence(
    sequence: str,
    protein_name: str,
    rule: ProteaseRule,
    missed_cleavages: int = 1,
    min_len: int = 2,
    max_len: int = 20,
) -> List[RawPeptide]:
    """Cleave a single protein sequence with given protease rule."""
    if not sequence:
        return []
    positions = _cleavage_positions(sequence, rule)
    # Build cleavage fragments (0 missed cleavages)
    cuts = [-1] + positions + [len(sequence) - 1]
    base_fragments: List[Tuple[int, int]] = []
    for i in range(len(cuts) - 1):
        start = cuts[i] + 1
        end = cuts[i + 1] + 1  # exclusive
        base_fragments.append((start, end))

    peptides: List[RawPeptide] = []
    seen: set = set()
    n = len(base_fragments)
    for i in range(n):
        for mc in range(missed_cleavages + 1):
            if i + mc >= n:
                break
            start = base_fragments[i][0]
            end = base_fragments[i + mc][1]
            seq = sequence[start:end]
            if min_len <= len(seq) <= max_len and seq not in seen:
                seen.add(seq)
                # Abundance heuristic: decreases with missed cleavages and length
                abundance = 1.0 / (1.0 + mc * 0.5) / (1.0 + max(0, len(seq) - 8) * 0.05)
                peptides.append(RawPeptide(
                    sequence=seq, parent_protein=protein_name,
                    start=start, end=end, missed_cleavages=mc,
                    enzyme_id=rule.id, abundance=abundance,
                ))
    return peptides


def cleave_sequence_union(
    sequence: str,
    protein_name: str,
    rules: List[ProteaseRule],
    missed_cleavages: int = 1,
    min_len: int = 2,
    max_len: int = 20,
    label: str = "cocktail",
) -> List[RawPeptide]:
    """Simultaneous digest by several endoproteases in one pot: a bond is cut if ANY of them cuts it, so fragments
    run between the union of all cleavage positions (not the union of separate digests)."""
    if not sequence or not rules:
        return []
    positions = sorted({pos for r in rules for pos in _cleavage_positions(sequence, r)})
    cuts = [-1] + positions + [len(sequence) - 1]
    base = [(cuts[i] + 1, cuts[i + 1] + 1) for i in range(len(cuts) - 1)]
    peptides: List[RawPeptide] = []
    seen: set = set()
    n = len(base)
    for i in range(n):
        for mc in range(missed_cleavages + 1):
            if i + mc >= n:
                break
            start, end = base[i][0], base[i + mc][1]
            seq = sequence[start:end]
            if min_len <= len(seq) <= max_len and seq not in seen:
                seen.add(seq)
                abundance = 1.0 / (1.0 + mc * 0.5) / (1.0 + max(0, len(seq) - 8) * 0.05)
                peptides.append(RawPeptide(sequence=seq, parent_protein=protein_name, start=start, end=end,
                                           missed_cleavages=mc, enzyme_id=label, abundance=abundance))
    return peptides


def run_hydrolysis(
    fasta_sequences: List[str],
    enzyme_ids: List[str],
    missed_cleavages: int = 1,
    min_len: int = 2,
    max_len: int = 20,
    max_peptides: int = 5000,
) -> List[RawPeptide]:
    """
    Run in-silico hydrolysis with pure enzymes.

    Sequential strategy:
    1. Endoproteases first (Alcalase, Trypsin, Chymotrypsin, Papain, Pepsin)
    2. Exopeptidases second (APN, CPA, CPB) - trim bitter termini
    3. Dipeptidase last - release free AA
    4. Modifiers (Glutaminase, GGT) - applied separately

    This models realistic hydrolysis where endoproteases generate peptides,
    then exopeptidases trim them for debittering.
    """
    all_peptides: List[RawPeptide] = []
    seen_seqs: set = set()

    # Separate enzymes by type
    endoproteases = []
    exopeptidases = []
    modifiers = []

    for eid in enzyme_ids:
        rule = get_protease(eid)
        if rule.is_modifier:
            modifiers.append(rule)
        elif rule.is_exopeptidase:
            exopeptidases.append(rule)
        else:
            endoproteases.append(rule)

    for fasta_text in fasta_sequences:
        entries = _parse_fasta(fasta_text)
        for protein_name, sequence in entries:
            if not sequence:
                continue

            # Step 1: Endoprotease cleavage
            step1_peptides: List[RawPeptide] = []
            for rule in endoproteases:
                frags = cleave_sequence(
                    sequence, protein_name, rule,
                    missed_cleavages=missed_cleavages,
                    min_len=min_len, max_len=max_len,
                )
                step1_peptides.extend(frags)

            # Step 2: Exopeptidase trimming (debittering)
            step2_peptides = step1_peptides
            for rule in exopeptidases:
                step2_peptides = _apply_exopeptidase(step2_peptides, rule)

            # Collect peptides
            for p in step2_peptides:
                if p.sequence not in seen_seqs:
                    seen_seqs.add(p.sequence)
                    all_peptides.append(p)

    all_peptides.sort(key=lambda p: p.abundance, reverse=True)
    return all_peptides[:max_peptides]
