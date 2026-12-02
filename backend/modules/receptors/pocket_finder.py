"""Geometric pocket detection (LIGSITE-style, Hendlich et al. 1997) with a membrane-aware option, used where a structure has no ligand to define the binding site.

Grid points outside the protein that are enclosed by protein along several of seven scan lines (three axes and four cube diagonals, both directions) are pocket points; connected
points form pockets, ranked by size and enclosure. It knows nothing about chemistry, so its output is a *candidate* site: `scripts/validate_pocket_finder.py` measures how often it recovers
real ligand sites (leave-ligand-out), and every receptor pocket found this way is tagged T3 and never treated as validated.

For 7TM receptors `extracellular_side(...)` finds the membrane axis (principal axis of the C-alpha atoms, signed towards the N-terminus) so the search can be restricted to the extracellular half,
where tastants bind."""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

DIRS = [np.array(d) for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1))]


def _shift(a: np.ndarray, d: np.ndarray, k: int) -> np.ndarray:
    out = np.zeros_like(a)
    src = [slice(None)] * 3; dst = [slice(None)] * 3
    for ax in range(3):
        s = int(d[ax]) * k
        if s > 0:
            src[ax] = slice(s, None); dst[ax] = slice(0, -s)
        elif s < 0:
            src[ax] = slice(0, s); dst[ax] = slice(-s, None)
    out[tuple(dst)] = a[tuple(src)]
    return out


def find_pockets(coords: np.ndarray, spacing: float = 1.0, atom_radius: float = 2.0, max_scan: float = 10.0, min_enclosed: int = 5, top: int = 5) -> List[Dict]:
    coords = np.asarray(coords, float)
    lo = coords.min(axis=0) - 8.0
    shape = np.ceil((coords.max(axis=0) + 8.0 - lo) / spacing).astype(int) + 1
    occ = np.zeros(shape, bool)
    tree = cKDTree(coords)
    gx, gy, gz = np.meshgrid(*[np.arange(n) for n in shape], indexing="ij")
    pts = np.stack([gx, gy, gz], -1).reshape(-1, 3) * spacing + lo
    d, _ = tree.query(pts, distance_upper_bound=atom_radius)
    occ_flat = np.isfinite(d)
    occ = occ_flat.reshape(shape)
    steps = int(max_scan / spacing)
    count = np.zeros(shape, int)
    for dvec in DIRS:
        step_len = np.linalg.norm(dvec)
        n = max(1, int(steps / step_len))
        fwd = np.zeros(shape, bool); bwd = np.zeros(shape, bool)
        for k in range(1, n + 1):
            fwd |= _shift(occ, dvec, k)
            bwd |= _shift(occ, -dvec, k)
        count += (fwd & bwd).astype(int)
    pocket = (~occ) & (count >= min_enclosed)
    lab, nlab = ndimage.label(pocket, structure=np.ones((3, 3, 3)))
    out = []
    for i in range(1, nlab + 1):
        m = lab == i
        n = int(m.sum())
        if n < 15:
            continue
        idx = np.argwhere(m)
        centre = idx.mean(axis=0) * spacing + lo
        out.append({"center": [float(x) for x in centre], "n_points": n, "mean_enclosure": float(count[m].mean()), "score": float(count[m].sum())})
    out.sort(key=lambda p: -p["score"])
    for r, p in enumerate(out[:top], 1):
        p["rank"] = r
    return out[:top]


def extracellular_side(ca_coords: np.ndarray, n_term: np.ndarray, c_term: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Membrane axis unit vector pointing to the extracellular side (towards the N-terminus) and the receptor centroid."""
    c = ca_coords.mean(axis=0)
    u, s, vt = np.linalg.svd(ca_coords - c, full_matrices=False)
    ax = vt[0]
    if np.dot(n_term.mean(axis=0) - c_term.mean(axis=0), ax) < 0:
        ax = -ax
    return ax, c


def find_pockets_gpcr(atoms_coord: np.ndarray, ca_coord: np.ndarray, top: int = 5) -> List[Dict]:
    """Pockets restricted to the extracellular half of a 7TM receptor (axis from the C-alpha trace; N-terminus taken as extracellular)."""
    ax, c = extracellular_side(ca_coord, ca_coord[:10], ca_coord[-10:])
    allp = find_pockets(atoms_coord, top=40)
    keep = [p for p in allp if float(np.dot(np.array(p["center"]) - c, ax)) > -2.0]
    for r, p in enumerate(keep[:top], 1):
        p["rank"] = r
    return keep[:top]
