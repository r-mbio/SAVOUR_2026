"""
SAVOUR — Sequential Hydrolysis
Supports multi-enzyme sequential hydrolysis strategies.

B3 fix: truly stepwise execution — step 1 peptides become the substrate
for step 2, rather than running all enzymes on the original FASTA together.
"""
from __future__ import annotations
from typing import Dict, List, Optional
from dataclasses import dataclass, field

from modules.hydrolysis.hydrolysis_engine import RawPeptide, run_hydrolysis, _apply_exopeptidase, _parse_fasta
from modules.hydrolysis.protease_rules import get_protease
from modules.hydrolysis.kinetic_hydrolysis import estimate_dh, simulate_kinetics


@dataclass
class StepResult:
    enzyme_id: str
    peptide_count: int
    dh_pct: float
    notes: str


@dataclass
class SequentialResult:
    strategy_name: str
    enzyme_sequence: List[str]
    peptides: List[RawPeptide]
    dh_pct: float
    estimated_bitterness_reduction: float  # 0-1, relative
    step_results: List[StepResult] = field(default_factory=list)
    notes: str = ""
    step_pools: List[List[tuple]] = field(default_factory=list)   # [(sequence, abundance)] after each step (record_pools=True)


# Recommended sequential strategies
SEQUENTIAL_STRATEGIES: Dict[str, Dict] = {
    "alcalase_aminopeptidase_n": {
        "enzymes": ["alcalase", "aminopeptidase_n"],
        "description": "Alcalase (endo) → pure exopeptidase follow-up. Best for debittering plant proteins.",
        "ph_step1": 8.0, "temp_step1": 55.0, "time_step1_h": 3.0,
        "ph_step2": 7.0, "temp_step2": 50.0, "time_step2_h": 2.0,
    },
    "papain_aminopeptidase_n": {
        "enzymes": ["papain", "aminopeptidase_n"],
        "description": "Papain (endo) → pure exopeptidase follow-up. Good for plant proteins at neutral pH.",
        "ph_step1": 6.5, "temp_step1": 60.0, "time_step1_h": 3.0,
        "ph_step2": 7.0, "temp_step2": 50.0, "time_step2_h": 2.0,
    },
    "neutrase_aminopeptidase_n": {
        "enzymes": ["neutrase", "aminopeptidase_n"],
        "description": "Neutrase (endo) → pure exopeptidase follow-up. Mild conditions, good for dairy.",
        "ph_step1": 7.0, "temp_step1": 45.0, "time_step1_h": 4.0,
        "ph_step2": 7.0, "temp_step2": 50.0, "time_step2_h": 2.0,
    },
    "pepsin_trypsin": {
        "enzymes": ["pepsin", "trypsin"],
        "description": "Pepsin (acid) → Trypsin (neutral). Mimics GI digestion. Research use.",
        "ph_step1": 2.0, "temp_step1": 37.0, "time_step1_h": 2.0,
        "ph_step2": 8.0, "temp_step2": 37.0, "time_step2_h": 2.0,
    },
}


def _peptides_to_pseudo_fasta(peptides: List[RawPeptide]):
    """
    Convert a peptide pool to pseudo-FASTA strings so it can be the substrate of the
    next step. Returns (fastas, index) where index maps each pseudo-header
    ("peptide_<i>") back to the source peptide it came from (highest abundance wins
    when a sequence occurs more than once), so downstream fragments can be mapped
    back to their original parent protein and coordinates.
    """
    best: Dict[str, RawPeptide] = {}
    for p in peptides:
        seq = p.sequence.upper()
        if seq not in best or p.abundance > best[seq].abundance:
            best[seq] = p

    fastas: List[str] = []
    index: Dict[str, RawPeptide] = {}
    for i, (seq, src) in enumerate(best.items()):
        header = f"peptide_{i}"
        fastas.append(f">{header}\n{seq}")
        index[header] = src
    return fastas, index


def _remap_to_parents(fragments: List[RawPeptide], index: Dict[str, RawPeptide]) -> List[RawPeptide]:
    """Map fragments of a pseudo-FASTA cleavage back to the original protein/coordinates
    and propagate the upstream abundance (a fragment cannot be more abundant than the
    peptide it came from)."""
    for f in fragments:
        src = index.get(f.parent_protein)
        if src is None:
            continue
        f.start, f.end = src.start + f.start, src.start + f.end
        f.parent_protein = src.parent_protein
        f.abundance = round(min(1.0, f.abundance * src.abundance), 4)
    return fragments


def _is_exopeptidase(enzyme_id: str) -> bool:
    """Return True if enzyme is an exopeptidase (trims termini rather than cleaving internally)."""
    exo_ids = {
        'aminopeptidase_n',
        'carboxypeptidase_a',
        'carboxypeptidase_b',
        'dipeptidase',
    }
    return enzyme_id.lower() in exo_ids or 'exo' in enzyme_id.lower()


_DEAMIDATING_MODIFIERS = {"glutaminase", "protein_glutaminase"}

# Acceptor residues GGT is known to favour at the gamma-Glu-X position, matching the
# exact motifs this codebase's own kokumi feature extraction already recognises as
# gamma-glutamyl-like (core/constants.py GAMMA_GLU_MOTIFS: EV, EL, EA, EM, EVG).
_GGT_ACCEPTOR_RESIDUES = {"V", "L", "A", "M"}


def _is_deamidating_modifier(enzyme_id: str) -> bool:
    """L-Glutaminase and Protein-Glutaminase both deamidate Gln→Glu (EC 3.5.1.2 /
    EC 3.5.1.44 respectively) — same residue-level chemistry, different substrate
    stage (free/peptide-bound Gln post-hydrolysis vs protein-bound Gln pre-hydrolysis).
    """
    return enzyme_id.lower() in _DEAMIDATING_MODIFIERS


def _apply_deamidation(sequence: str) -> str:
    """Convert Gln (Q) -> Glu (E): the actual chemistry of glutamine deamidation,
    which increases free/peptide-bound glutamate and therefore predicted umami
    (UMAMI_AA = {D, E} in core/constants.py)."""
    return sequence.replace("Q", "E")


def _apply_ggt_tagging(peptides: List[RawPeptide], enzyme_id: str) -> List[RawPeptide]:
    """GGT (EC 2.3.2.2) transfers a gamma-glutamyl group from a donor (here: any Glu
    residue already present in the pool, used as a proxy for free/peptide-bound
    glutamate availability) onto an acceptor amino acid, forming a new gamma-Glu-X
    peptide — the real kokumi-active species (e.g. gamma-Glu-Val-Gly). This generates
    new short gamma-Glu-X peptides from the most abundant short acceptor candidates
    already in the pool, added alongside (not replacing) the existing peptides — GGT
    creates new molecular species, it doesn't consume the whole substrate pool.
    Limited to a handful of candidates: real GGT activity is donor/acceptor-limited,
    not exhaustive, and this avoids combinatorial blow-up.
    """
    import copy

    has_donor = any("E" in p.sequence for p in peptides)
    if not has_donor:
        return peptides

    acceptors = sorted(
        (p for p in peptides if len(p.sequence) <= 3 and p.sequence[0] in _GGT_ACCEPTOR_RESIDUES),
        key=lambda p: p.abundance, reverse=True,
    )[:5]

    tagged = list(peptides)
    seen = {p.sequence for p in peptides}
    for p in acceptors:
        new_seq = ("E" + p.sequence)[:4]  # cap at gamma-Glu-Val-Gly length (4 residues)
        if new_seq in seen:
            continue
        new_p = copy.copy(p)
        new_p.sequence = new_seq
        new_p.enzyme_id = enzyme_id
        new_p.abundance = round(p.abundance * 0.3, 4)  # GGT reaction yield, not 1:1
        tagged.append(new_p)
        seen.add(new_seq)
    return tagged


def _is_modifier(enzyme_id: str) -> bool:
    """Return True if enzyme is a modifier (Glutaminase, Protein-Glutaminase, GGT) —
    these do not cleave peptide bonds at all, so running them through run_hydrolysis()
    would treat them as a zero-cleavage-site endoprotease: the whole input sequence
    comes back as one oversized "peptide", gets filtered out by max_len, and the
    cascade silently produces zero peptides from that point on. Glutaminase/
    Protein-Glutaminase get their real Gln->Glu effect via _apply_deamidation(); GGT
    gets its real gamma-Glu-X tagging effect via _apply_ggt_tagging().
    """
    try:
        from modules.hydrolysis.protease_rules import get_protease
        return get_protease(enzyme_id).is_modifier
    except ValueError:
        return False


ACTIVE_FRACTION = 0.25     # an enzyme counts as working in a shared-condition cocktail above this relative activity


def run_cocktail_hydrolysis(
    fasta_sequences: List[str],
    enzyme_ids: List[str],
    pH: float,
    temperature_c: float,
    time_h: float,
    missed_cleavages: int = 1,
    min_len: int = 2,
    max_len: int = 20,
    max_peptides: int = 3000,
    enzyme_substrate_ratio: float = 2.0,
    record_pools: bool = False,
) -> SequentialResult:
    """One-pot cocktail: every enzyme acts at the same time at ONE shared pH and temperature.

    Simplifications (stated in the reports): an enzyme contributes if its relative pH x temperature activity at the shared
    condition is >= 25 % (otherwise it is reported as inactive and ignored); the endoproteases cut the union of their
    cleavage sites; exopeptidases then trim the termini of that pool; modifiers (glutaminase, GGT) act on the pool. DH
    uses the mean activity of the enzymes in the pot with the total enzyme dose shared between them."""
    from modules.hydrolysis.hydrolysis_engine import cleave_sequence_union
    rules = [get_protease(e) for e in enzyme_ids]
    act = {r.id: r.ph_activity_factor(pH) * r.temp_activity_factor(temperature_c) for r in rules}
    active = [r for r in rules if act[r.id] >= ACTIVE_FRACTION]
    inactive = [r.id for r in rules if act[r.id] < ACTIVE_FRACTION]
    endos = [r for r in active if not r.is_modifier and not r.is_exopeptidase]
    exos = [r for r in active if r.is_exopeptidase]
    mods = [r for r in active if r.is_modifier]
    pool: List[RawPeptide] = []
    seen: set = set()
    for fasta in fasta_sequences:
        for header, seq in _parse_fasta(fasta):
            for p in cleave_sequence_union(seq, header, endos, missed_cleavages, min_len, max_len):
                if p.sequence not in seen:
                    seen.add(p.sequence)
                    pool.append(p)
    for r in exos:
        pool = _apply_exopeptidase(pool, r)
    for r in mods:
        if _is_deamidating_modifier(r.id):
            import copy
            new = []
            for p in pool:
                q = copy.copy(p)
                q.sequence = _apply_deamidation(p.sequence)
                new.append(q)
            pool = new
        elif r.id.lower() == "ggt":
            pool = _apply_ggt_tagging(pool, r.id)
    pool = [p for p in pool if min_len <= len(p.sequence) <= max_len]
    pool.sort(key=lambda p: p.abundance, reverse=True)
    pool = pool[:max_peptides]
    dh = estimate_dh([r.id for r in active if not r.is_modifier], pH, temperature_c, time_h,
                     enzyme_substrate_ratio=enzyme_substrate_ratio) if endos or exos else 0.0
    note = f"Cocktail ({' + '.join(enzyme_ids)}) at pH {pH:.1f}, {temperature_c:.0f} °C."
    if inactive:
        note += " Inactive at this shared condition (ignored): " + ", ".join(inactive) + "."
    return SequentialResult(
        strategy_name="cocktail_" + "_".join(enzyme_ids), enzyme_sequence=list(enzyme_ids), peptides=pool, dh_pct=round(dh, 2),
        estimated_bitterness_reduction=0.35 if exos else 0.0,
        step_results=[StepResult(enzyme_id="+".join(enzyme_ids), peptide_count=len(pool), dh_pct=round(dh, 2), notes=note)],
        notes=note, step_pools=[[(p.sequence, p.abundance) for p in pool]] if record_pools else [])


def run_sequential_hydrolysis(
    fasta_sequences: List[str],
    enzyme_ids: List[str],
    pH: float,
    temperature_c: float,
    time_h: float,
    missed_cleavages: int = 1,
    min_len: int = 2,
    max_len: int = 20,
    max_peptides: int = 3000,
    enzyme_substrate_ratio: float = 2.0,
    step_pH: Optional[List[float]] = None,
    step_temperature_c: Optional[List[float]] = None,
    step_enzyme_substrate_ratio: Optional[List[float]] = None,
    step_time_h: Optional[List[float]] = None,
    record_pools: bool = False,
    simultaneous: bool = False,
) -> SequentialResult:
    """
    Run sequential hydrolysis: apply enzymes in order, each step refining
    the peptide pool from the previous step.

    B3 fix: step N peptides become the substrate for step N+1.
    If a pure exopeptidase appears in the sequence, it receives the trimmed
    pool from the previous step and applies exopeptidase trimming before its
    own cleavage pass.

    Parameters
    ----------
    fasta_sequences : original protein FASTA sequences
    enzyme_ids : ordered list of enzyme identifiers
    pH : reaction pH, used as the fallback for any step without a step_pH override
    temperature_c : reaction temperature (°C), same fallback rule as pH
    time_h : total hydrolysis time, split evenly across steps unless step_time_h overrides
    enzyme_substrate_ratio : E/S ratio (% w/w), fallback for any step without a
        step_enzyme_substrate_ratio override
    step_pH, step_temperature_c : optional per-enzyme pH/temperature, same length and
        order as enzyme_ids. Without this, a cascade like Pepsin (pH 2 optimum) then
        Trypsin (pH 8 optimum) would have BOTH enzymes' DH contribution evaluated at
        one shared pH that suits neither — even though such a cascade in practice
        implies adjusting pH between steps (e.g. neutralising after the acid step).
    step_enzyme_substrate_ratio, step_time_h : optional per-step E:S ratio / duration,
        same semantics as step_pH — real cascades often use different enzyme loading
        and stage length per step, not one shared ratio and an even time split.
    """
    if enzyme_ids and simultaneous and len(enzyme_ids) > 1:
        return run_cocktail_hydrolysis(
            fasta_sequences, enzyme_ids, pH, temperature_c, time_h, missed_cleavages=missed_cleavages, min_len=min_len,
            max_len=max_len, max_peptides=max_peptides, enzyme_substrate_ratio=enzyme_substrate_ratio, record_pools=record_pools)
    if not enzyme_ids:
        return SequentialResult(
            strategy_name="none", enzyme_sequence=[],
            peptides=[], dh_pct=0.0,
            estimated_bitterness_reduction=0.0,
            notes="No enzymes specified.",
        )

    strategy_name = "_".join(enzyme_ids)
    step_results: List[StepResult] = []
    even_time_per_step = time_h / len(enzyme_ids)

    def _step_time(idx: int) -> float:
        if step_time_h is not None and idx < len(step_time_h):
            return step_time_h[idx]
        return even_time_per_step

    def _step_es_ratio(idx: int) -> float:
        if step_enzyme_substrate_ratio is not None and idx < len(step_enzyme_substrate_ratio):
            return step_enzyme_substrate_ratio[idx]
        return enzyme_substrate_ratio

    def _intact_proteins(deamidate: bool = False) -> List[RawPeptide]:
        return [
            RawPeptide(sequence=_apply_deamidation(seq) if deamidate else seq,
                       parent_protein=header, start=0, end=len(seq),
                       missed_cleavages=0, enzyme_id=enzyme_ids[0], abundance=1.0)
            for fasta in fasta_sequences
            for header, seq in _parse_fasta(fasta)
        ]

    # Step 1: run first enzyme on original FASTA
    current_enzyme = enzyme_ids[0]
    current_peptides: List[RawPeptide] = []

    if _is_modifier(current_enzyme):
        # Modifier (e.g. Protein-Glutaminase) as first enzyme: its realistic use is on
        # the INTACT protein before proteolysis. It cannot cleave, so the whole sequence
        # is passed through unfiltered (length filtering happens once, at the end).
        current_peptides = _intact_proteins(deamidate=_is_deamidating_modifier(current_enzyme))
    elif _is_exopeptidase(current_enzyme):
        # An exopeptidase has no free termini to act on in an intact protein beyond the
        # chain ends, so it contributes nothing yet; the substrate is passed on intact
        # for the following endoprotease instead of silently ending the cascade.
        current_peptides = _apply_exopeptidase(_intact_proteins(), get_protease(current_enzyme))
    else:
        current_peptides = run_hydrolysis(
            fasta_sequences, [current_enzyme],
            missed_cleavages=missed_cleavages,
            min_len=min_len, max_len=max_len,
            max_peptides=max_peptides,
        )

    step1_ph = step_pH[0] if step_pH else pH
    step1_temp = step_temperature_c[0] if step_temperature_c else temperature_c
    step_dh = estimate_dh(
        [current_enzyme], step1_ph, step1_temp, _step_time(0),
        enzyme_substrate_ratio=_step_es_ratio(0),
    )
    step_results.append(StepResult(
        enzyme_id=current_enzyme,
        peptide_count=len(current_peptides),
        dh_pct=round(step_dh, 2),
        notes=f"Step 1: {current_enzyme} on original FASTA → {len(current_peptides)} peptides",
    ))
    step_pools: List[List[tuple]] = []
    if record_pools:
        step_pools.append([(p.sequence, p.abundance) for p in current_peptides])

    # Steps 2+: each enzyme operates on the peptide pool from the previous step
    cumulative_dh = step_dh

    for step_idx, enzyme_id in enumerate(enzyme_ids[1:], start=2):
        if not current_peptides:
            break

        if _is_modifier(enzyme_id):
            # Modifiers cannot cleave: L-Glutaminase gets its real Gln->Glu effect,
            # GGT generates gamma-Glu-X kokumi peptides alongside the existing pool.
            if _is_deamidating_modifier(enzyme_id):
                import copy
                deamidated = []
                for p in current_peptides:
                    new_p = copy.copy(p)
                    new_p.sequence = _apply_deamidation(p.sequence)
                    deamidated.append(new_p)
                current_peptides = deamidated
            elif enzyme_id.lower() == "ggt":
                current_peptides = _apply_ggt_tagging(current_peptides, enzyme_id)
        elif _is_exopeptidase(enzyme_id):
            # Exopeptidase: trims termini of the existing pool with its own specificity
            current_peptides = _apply_exopeptidase(current_peptides, get_protease(enzyme_id))
            current_peptides = current_peptides[:max_peptides]
        else:
            # Endopeptidase: cleave the peptide pool further, keep original provenance
            pseudo_fastas, index = _peptides_to_pseudo_fasta(current_peptides)
            current_peptides = _remap_to_parents(
                run_hydrolysis(
                    pseudo_fastas, [enzyme_id],
                    missed_cleavages=missed_cleavages,
                    min_len=min_len, max_len=max_len,
                    max_peptides=max_peptides,
                ),
                index,
            )

        step_ph = step_pH[step_idx - 1] if step_pH and step_idx - 1 < len(step_pH) else pH
        step_temp = (
            step_temperature_c[step_idx - 1] if step_temperature_c and step_idx - 1 < len(step_temperature_c)
            else temperature_c
        )
        step_dh = estimate_dh(
            [enzyme_id], step_ph, step_temp, _step_time(step_idx - 1),
            enzyme_substrate_ratio=_step_es_ratio(step_idx - 1),
        )
        # Cumulative DH: each step adds a fraction of remaining potential
        cumulative_dh = min(85.0, cumulative_dh + step_dh * (1.0 - cumulative_dh / 100.0))

        step_results.append(StepResult(
            enzyme_id=enzyme_id,
            peptide_count=len(current_peptides),
            dh_pct=round(step_dh, 2),
            notes=(
                f"Step {step_idx}: {enzyme_id} on step {step_idx-1} pool "
                f"→ {len(current_peptides)} peptides"
                + (" (exopeptidase trimming applied)" if _is_exopeptidase(enzyme_id) else "")
            ),
        ))
        if record_pools:
            step_pools.append([(p.sequence, p.abundance) for p in current_peptides])

    # Only true peptides leave the cascade: intact proteins that were never cleaved
    # (e.g. a modifier- or exopeptidase-only cascade) are not hydrolysate peptides.
    current_peptides = [p for p in current_peptides if min_len <= len(p.sequence) <= max_len]
    current_peptides.sort(key=lambda p: p.abundance, reverse=True)
    current_peptides = current_peptides[:max_peptides]

    # Estimate bitterness reduction from sequential strategy
    has_exo = any(_is_exopeptidase(e) for e in enzyme_ids)
    bitter_reduction = 0.0
    if has_exo and len(enzyme_ids) > 1:
        bitter_reduction = 0.5
    elif has_exo:
        bitter_reduction = 0.35

    notes = f"Sequential strategy: {' → '.join(enzyme_ids)}. "
    if has_exo:
        notes += "Exopeptidase step applied to peptide pool from previous step (B3 fix). "
        notes += "Hydrophobic termini trimmed before scoring."
    notes += f" Total estimated DH: {cumulative_dh:.1f}%."

    return SequentialResult(
        strategy_name=strategy_name,
        enzyme_sequence=enzyme_ids,
        peptides=current_peptides,
        dh_pct=round(cumulative_dh, 2),
        estimated_bitterness_reduction=bitter_reduction,
        step_results=step_results,
        notes=notes,
        step_pools=step_pools,
    )
