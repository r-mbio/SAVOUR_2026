"""Template-based transfer of a ligand site from a ligand-bound reference structure to a homologous receptor (experimental or AlphaFold).

Method: global pairwise alignment of the two sequences (BLOSUM62, affine gaps), then a local superposition on the C-alpha atoms of the aligned residues that line the reference pocket (within
`neigh` A of the ligand), with iterative rejection of outliers; the reference ligand centroid is carried into the target frame. Confidence is reported, never assumed:
  identity   sequence identity over aligned positions
  rmsd       C-alpha RMSD of the superposed pocket-lining pairs after rejection
  kept       share of the pocket-lining pairs that survived rejection
scripts/validate_pocket_transfer.py measures how far the transferred centre lies from the real ligand when the answer is known (leave-one-out over the ligand-bound structures)."""
from __future__ import annotations

from typing import Dict, Optional, Tuple

import numpy as np
import biotite.sequence as seq
import biotite.sequence.align as align
import biotite.structure as struc
from scipy.spatial import cKDTree

_MATRIX = align.SubstitutionMatrix.std_protein_matrix()
_AA3 = struc.info.link_type  # noqa: F401  (import check only)


def _one_letter(res_names) -> str:
    out = []
    for n in res_names:
        try:
            out.append(seq.ProteinSequence.convert_letter_3to1(str(n)))
        except KeyError:
            out.append("X")
    return "".join(out)


def ca_trace(atoms, chains) -> Tuple[np.ndarray, str, np.ndarray]:
    """C-alpha coordinates, one-letter sequence and residue ids of the given chains (first CA per residue)."""
    sel = atoms[(~atoms.hetero) & np.isin(atoms.chain_id, chains) & (atoms.atom_name == "CA")]
    return sel.coord.copy(), _one_letter(sel.res_name), sel.res_id.copy()


def transfer_site(ref_ca: np.ndarray, ref_seq: str, ref_lig_centroid: np.ndarray, tgt_ca: np.ndarray, tgt_seq: str, neigh: float = 14.0, rounds: int = 6) -> Optional[Dict]:
    s1 = seq.ProteinSequence(ref_seq.replace("X", "A").replace("U", "C"))
    s2 = seq.ProteinSequence(tgt_seq.replace("X", "A").replace("U", "C"))
    aln = align.align_optimal(s1, s2, _MATRIX, gap_penalty=(-10, -1), local=False, max_number=1)[0]
    trace = aln.trace
    pairs = trace[(trace[:, 0] >= 0) & (trace[:, 1] >= 0)]
    if len(pairs) < 40:
        return None
    ident = float(np.mean([ref_seq[i] == tgt_seq[j] for i, j in pairs]))
    ref_xyz, tgt_xyz = ref_ca[pairs[:, 0]], tgt_ca[pairs[:, 1]]
    near = np.linalg.norm(ref_xyz - ref_lig_centroid, axis=1) <= neigh
    if near.sum() < 12:
        return None
    keep = near.copy()
    for _ in range(rounds):
        if keep.sum() < 8:
            return None
        sup, transform = struc.superimpose(tgt_xyz[keep], ref_xyz[keep])         # fixed = target, mobile = reference: the transform maps reference coordinates into the target frame
        moved = transform.apply(ref_xyz)
        d = np.linalg.norm(moved - tgt_xyz, axis=1)
        rmsd = float(np.sqrt(np.mean(d[keep] ** 2)))
        new_keep = near & (d <= max(2.5, 2.0 * rmsd))
        if (new_keep == keep).all():
            break
        keep = new_keep
    seq_rmsd = rmsd
    # structure-based refinement: re-pair every pocket-lining reference C-alpha with its nearest target C-alpha (<= 4 A, one-to-one) and re-fit, which corrects register errors of the sequence alignment
    ref_near = ref_ca[np.linalg.norm(ref_ca - ref_lig_centroid, axis=1) <= neigh]
    tree = cKDTree(tgt_ca)
    matched = np.zeros(len(ref_near), bool)
    for _ in range(15):
        moved = transform.apply(ref_near)
        d, idx = tree.query(moved)
        order = np.argsort(d)
        used, m = set(), np.zeros(len(ref_near), bool)
        for i in order:
            if d[i] <= 4.0 and idx[i] not in used:
                used.add(idx[i]); m[i] = True
        if m.sum() < 8:
            break
        sup, new_t = struc.superimpose(tgt_ca[idx[m]], ref_near[m])
        converged = m.sum() == matched.sum() and bool((m == matched).all())
        transform, matched = new_t, m
        if converged:
            break
    if matched.sum() >= 8:
        d_fin = np.linalg.norm(transform.apply(ref_near[matched]) - tgt_ca[idx[matched]], axis=1)
        rmsd = float(np.sqrt(np.mean(d_fin ** 2))); kept = float(matched.sum() / len(ref_near))
    else:
        kept = float(keep.sum() / near.sum())
    centre = transform.apply(ref_lig_centroid[None, :])[0]
    return {"center": [float(x) for x in centre], "identity": ident, "rmsd": rmsd, "seq_rmsd": seq_rmsd, "kept": kept, "n_pairs": int(len(pairs)), "n_pocket_pairs": int(near.sum())}
