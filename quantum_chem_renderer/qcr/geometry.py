"""Molecular geometry: containers, XYZ I/O, bond perception, orientation.

Bond perception policy
----------------------
Distance criteria alone produce nonsense around transition metals -- they
either invent M...H contacts or miss long dative bonds.  This module therefore
uses a layered approach, in order of decreasing trustworthiness:

1. **Quantum-mechanical bond orders** (ORCA's Mayer analysis) when available.
   A bond exists if its Mayer bond order exceeds a threshold *and* the
   interatomic distance is physically plausible.  This is the only layer that
   can honestly distinguish a dative Pd-O interaction from a non-bond.
2. **Element-aware distance rules** otherwise, with separate tolerances for
   main-group/main-group, metal/donor and hydrogen contacts, plus a
   coordination-number cap on metals.

Metal-ligand contacts found by rule 2 are labelled ``coordination`` rather
than ``single`` so the figure never implies a covalent order the calculation
does not support.
"""

from __future__ import annotations

import os
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from . import elements
from .units import BOHR_TO_ANG

BOND_SINGLE = "single"
BOND_DOUBLE = "double"
BOND_TRIPLE = "triple"
BOND_AROMATIC = "aromatic"
BOND_COORDINATION = "coordination"
BOND_PARTIAL = "partial"
BOND_KINDS = (BOND_SINGLE, BOND_DOUBLE, BOND_TRIPLE, BOND_AROMATIC,
              BOND_COORDINATION, BOND_PARTIAL)


class Bond:
    __slots__ = ("i", "j", "order", "kind", "length", "source")

    def __init__(self, i: int, j: int, order: float = 1.0,
                 kind: str = BOND_SINGLE, length: float = 0.0,
                 source: str = "distance"):
        self.i = int(i)
        self.j = int(j)
        self.order = float(order)
        self.kind = kind
        self.length = float(length)
        self.source = source

    def key(self) -> Tuple[int, int]:
        return (self.i, self.j) if self.i < self.j else (self.j, self.i)

    def as_dict(self) -> Dict[str, object]:
        return {"i": self.i, "j": self.j, "order": self.order,
                "kind": self.kind, "length_ang": round(self.length, 4),
                "source": self.source}

    def __repr__(self) -> str:  # pragma: no cover
        return "<Bond %d-%d %s %.2f>" % (self.i, self.j, self.kind, self.order)


class Molecule:
    """Atoms, optional bonds and the scalar metadata figures need to be
    labelled honestly."""

    def __init__(self, numbers, coords, labels: Optional[Sequence[str]] = None,
                 charge: Optional[int] = None, multiplicity: Optional[int] = None,
                 title: str = "", source: Optional[str] = None):
        self.numbers = np.asarray(numbers, dtype=np.int32).reshape(-1)
        self.coords = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
        if self.numbers.shape[0] != self.coords.shape[0]:
            raise ValueError("numbers/coords length mismatch (%d vs %d)"
                             % (self.numbers.shape[0], self.coords.shape[0]))
        self.labels: List[str] = list(labels) if labels else [
            "%s%d" % (elements.symbol(int(z)), i + 1)
            for i, z in enumerate(self.numbers)]
        self.charge = charge
        self.multiplicity = multiplicity
        self.title = title
        self.source = source
        self.bonds: List[Bond] = []
        self.properties: Dict[str, object] = {}

    # -- basics ------------------------------------------------------------
    @property
    def natoms(self) -> int:
        return int(self.numbers.shape[0])

    def symbols(self) -> List[str]:
        return [elements.symbol(int(z)) for z in self.numbers]

    def formula(self) -> str:
        """Hill-order empirical formula."""
        from collections import Counter
        c = Counter(self.symbols())
        parts = []
        for sym in ("C", "H"):
            if c.pop(sym, 0):
                pass
        c2 = Counter(self.symbols())
        out = ""
        if c2.get("C"):
            out += "C" + (str(c2["C"]) if c2["C"] > 1 else "")
            if c2.get("H"):
                out += "H" + (str(c2["H"]) if c2["H"] > 1 else "")
            rest = sorted(k for k in c2 if k not in ("C", "H"))
        else:
            rest = sorted(c2)
        for k in rest:
            out += k + (str(c2[k]) if c2[k] > 1 else "")
        return out or "".join(parts)

    def masses(self) -> np.ndarray:
        return np.array([elements.BY_Z.get(int(z), elements._DUMMY).mass
                         for z in self.numbers])

    def center_of_mass(self) -> np.ndarray:
        m = self.masses()
        tot = m.sum()
        if tot <= 0:
            return self.coords.mean(axis=0)
        return (self.coords * m[:, None]).sum(axis=0) / tot

    def centroid(self) -> np.ndarray:
        return self.coords.mean(axis=0) if self.natoms else np.zeros(3)

    def radius(self) -> float:
        if self.natoms == 0:
            return 1.0
        c = self.centroid()
        return float(np.linalg.norm(self.coords - c, axis=1).max())

    def bounds(self) -> Tuple[np.ndarray, np.ndarray]:
        if self.natoms == 0:
            return np.zeros(3), np.zeros(3)
        return self.coords.min(axis=0), self.coords.max(axis=0)

    def metal_indices(self) -> List[int]:
        return [i for i, z in enumerate(self.numbers) if elements.is_metal(int(z))]

    def heavy_indices(self) -> List[int]:
        return [i for i, z in enumerate(self.numbers) if int(z) != 1]

    def copy(self) -> "Molecule":
        m = Molecule(self.numbers.copy(), self.coords.copy(), list(self.labels),
                     self.charge, self.multiplicity, self.title, self.source)
        m.bonds = [Bond(b.i, b.j, b.order, b.kind, b.length, b.source)
                   for b in self.bonds]
        m.properties = dict(self.properties)
        return m

    def distance_matrix(self) -> np.ndarray:
        d = self.coords[:, None, :] - self.coords[None, :, :]
        return np.sqrt((d * d).sum(axis=2))

    def rmsd_to(self, other: "Molecule") -> float:
        if other.natoms != self.natoms:
            return float("inf")
        d = np.linalg.norm(self.coords - other.coords, axis=1)
        return float(np.sqrt(np.mean(d * d)))

    def __repr__(self) -> str:  # pragma: no cover
        return "<Molecule %s natoms=%d>" % (self.formula(), self.natoms)


# ---------------------------------------------------------------------------
# XYZ I/O
# ---------------------------------------------------------------------------
def read_xyz(path: str, frame: int = -1) -> Molecule:
    """Read a (possibly multi-frame) XYZ file.  ``frame=-1`` takes the last,
    which is the converged geometry in an ORCA trajectory file."""
    path = os.fspath(path)
    with open(path, "r", errors="replace") as fh:
        lines = fh.read().splitlines()
    frames: List[Tuple[str, List[Tuple[int, float, float, float]]]] = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            n = int(line.split()[0])
        except (ValueError, IndexError):
            i += 1
            continue
        title = lines[i + 1] if i + 1 < len(lines) else ""
        atoms = []
        for k in range(n):
            idx = i + 2 + k
            if idx >= len(lines):
                raise ValueError(
                    "XYZ file '%s' ends mid-frame (expected %d atoms)."
                    % (path, n))
            p = lines[idx].split()
            if len(p) < 4:
                raise ValueError(
                    "Malformed atom line %d in '%s': %r" % (idx + 1, path, lines[idx]))
            z = elements.parse_element_field(p[0]) or 0
            atoms.append((z, float(p[1]), float(p[2]), float(p[3])))
        frames.append((title, atoms))
        i += 2 + n
    if not frames:
        raise ValueError("No frames found in XYZ file '%s'." % path)
    title, atoms = frames[frame]
    numbers = [a[0] for a in atoms]
    coords = [[a[1], a[2], a[3]] for a in atoms]
    mol = Molecule(numbers, coords, title=title.strip(), source=path)
    mol.properties["n_frames"] = len(frames)
    return mol


def write_xyz(path: str, mol: Molecule, comment: str = "") -> str:
    with open(path, "w", newline="\n") as fh:
        fh.write("%d\n" % mol.natoms)
        fh.write((comment or mol.title or "").replace("\n", " ") + "\n")
        for z, c in zip(mol.numbers, mol.coords):
            fh.write("%-3s %14.8f %14.8f %14.8f\n"
                     % (elements.symbol(int(z)), c[0], c[1], c[2]))
    return path


# ---------------------------------------------------------------------------
# Bond perception
# ---------------------------------------------------------------------------
class BondSettings:
    """Tunables exposed in the UI.  Defaults chosen for coordination
    complexes, which is where naive perception fails hardest."""

    def __init__(self):
        self.tolerance = 1.20            # main-group scale on sum of covalent radii
        self.metal_tolerance = 1.12      # tighter: metals have soft, long contacts
        self.hydrogen_tolerance = 1.15
        self.max_metal_coordination = 8
        self.metal_needs_donor = True    # metals bond only to plausible donors
        self.allow_metal_metal = True
        self.allow_metal_hydride = True
        self.hydrogen_single_bond = True  # each H keeps only its closest partner
        self.mayer_threshold = 0.15      # below this, no bond is drawn
        self.mayer_max_length_factor = 1.6
        self.use_mayer = True


def _neighbor_pairs(coords: np.ndarray, cutoff: float) -> np.ndarray:
    """All index pairs closer than ``cutoff`` using a uniform spatial hash."""
    n = coords.shape[0]
    if n < 2:
        return np.zeros((0, 2), dtype=np.int64)
    if n <= 600:  # dense is faster and simpler below this size
        d = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
        iu = np.triu_indices(n, k=1)
        m = d[iu] < cutoff
        return np.stack([iu[0][m], iu[1][m]], axis=1)

    lo = coords.min(axis=0)
    cell = max(cutoff, 1e-6)
    keys = np.floor((coords - lo) / cell).astype(np.int64)
    buckets: Dict[Tuple[int, int, int], List[int]] = {}
    for idx, k in enumerate(map(tuple, keys)):
        buckets.setdefault(k, []).append(idx)
    pairs = set()
    offsets = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    c2 = cutoff * cutoff
    for k, members in buckets.items():
        for off in offsets:
            nk = (k[0] + off[0], k[1] + off[1], k[2] + off[2])
            other = buckets.get(nk)
            if not other:
                continue
            for i in members:
                for j in other:
                    if j <= i:
                        continue
                    d = coords[i] - coords[j]
                    if float(d @ d) < c2:
                        pairs.add((i, j))
    if not pairs:
        return np.zeros((0, 2), dtype=np.int64)
    return np.array(sorted(pairs), dtype=np.int64)


def perceive_bonds(mol: Molecule, settings: Optional[BondSettings] = None,
                   mayer: Optional[Dict[Tuple[int, int], float]] = None
                   ) -> List[Bond]:
    """Return a bond list for ``mol``.  Does not mutate the molecule."""
    s = settings or BondSettings()
    n = mol.natoms
    if n < 2:
        return []
    z = mol.numbers.astype(int)
    radii = np.array([elements.covalent_radius(int(x)) for x in z])
    max_r = float(radii.max()) if radii.size else 1.0
    cutoff = 2.0 * max_r * max(s.tolerance, s.metal_tolerance) + 0.1

    pairs = _neighbor_pairs(mol.coords, cutoff)
    if pairs.size == 0:
        return []
    d = np.linalg.norm(mol.coords[pairs[:, 0]] - mol.coords[pairs[:, 1]], axis=1)

    bonds: List[Bond] = []
    have_mayer = bool(mayer) and s.use_mayer

    for (i, j), dist in zip(pairs, d):
        zi, zj = int(z[i]), int(z[j])
        rsum = radii[i] + radii[j]
        mi, mj = elements.is_metal(zi), elements.is_metal(zj)
        is_h = (zi == 1) or (zj == 1)

        if have_mayer:
            bo = mayer.get((min(i, j), max(i, j)))
            if bo is None:
                continue
            if bo < s.mayer_threshold:
                continue
            if dist > rsum * s.mayer_max_length_factor:
                continue  # long-range through-space BO artefact
            kind = classify_bond_order(bo, mi or mj)
            bonds.append(Bond(i, j, bo, kind, float(dist), "mayer"))
            continue

        # --- distance-based fallback ------------------------------------
        if mi and mj:
            if not s.allow_metal_metal:
                continue
            tol = s.metal_tolerance
        elif mi or mj:
            metal_z, other_z = (zi, zj) if mi else (zj, zi)
            if other_z == 1:
                if not s.allow_metal_hydride or dist > 2.1:
                    continue
            elif s.metal_needs_donor and other_z not in elements.DONOR_ATOMS:
                continue
            tol = s.metal_tolerance
        elif is_h:
            tol = s.hydrogen_tolerance
        else:
            tol = s.tolerance

        if dist > rsum * tol or dist < 0.35:
            continue
        if zi == 1 and zj == 1:
            continue  # never draw H-H in a molecular structure
        kind = BOND_COORDINATION if (mi or mj) and not (zi == 1 or zj == 1) \
            else BOND_SINGLE
        if mi and mj:
            kind = BOND_SINGLE
        bonds.append(Bond(i, j, 1.0, kind, float(dist), "distance"))

    bonds = _prune_hydrogens(mol, bonds, s)
    bonds = _cap_metal_coordination(mol, bonds, s)
    _flag_ring_bonds(mol, bonds)
    return bonds


def classify_bond_order(bo: float, involves_metal: bool) -> str:
    """Map a Mayer bond order onto a drawing style.

    Thresholds are deliberately conservative: anything genuinely ambiguous is
    drawn as ``partial`` (a single line) rather than asserting a double bond.
    """
    if involves_metal:
        return BOND_COORDINATION if bo < 0.75 else BOND_SINGLE
    if bo < 0.55:
        return BOND_COORDINATION
    if bo < 1.30:
        return BOND_SINGLE
    if bo < 1.70:
        return BOND_AROMATIC
    if bo < 2.45:
        return BOND_DOUBLE
    return BOND_TRIPLE


def _prune_hydrogens(mol: Molecule, bonds: List[Bond],
                     s: BondSettings) -> List[Bond]:
    if not s.hydrogen_single_bond:
        return bonds
    best: Dict[int, Bond] = {}
    out: List[Bond] = []
    for b in bonds:
        h = None
        if int(mol.numbers[b.i]) == 1:
            h = b.i
        if int(mol.numbers[b.j]) == 1:
            # H-H already excluded; if both are H keep the shorter anyway
            h = b.j if h is None else h
        if h is None:
            out.append(b)
            continue
        cur = best.get(h)
        if cur is None or b.length < cur.length:
            best[h] = b
    out.extend(best.values())
    return out


def _cap_metal_coordination(mol: Molecule, bonds: List[Bond],
                            s: BondSettings) -> List[Bond]:
    if s.max_metal_coordination <= 0:
        return bonds
    by_metal: Dict[int, List[Bond]] = {}
    for b in bonds:
        for a in (b.i, b.j):
            if elements.is_metal(int(mol.numbers[a])):
                by_metal.setdefault(a, []).append(b)
    drop = set()
    for m, bl in by_metal.items():
        if len(bl) <= s.max_metal_coordination:
            continue
        # keep the strongest (highest order, then shortest)
        ordered = sorted(bl, key=lambda b: (-b.order, b.length))
        for b in ordered[s.max_metal_coordination:]:
            drop.add(id(b))
    return [b for b in bonds if id(b) not in drop]


def _flag_ring_bonds(mol: Molecule, bonds: List[Bond]) -> None:
    """Mark ring membership (used to keep 'aromatic' honest).

    An edge lies on a cycle exactly when it is not a bridge; bridges are found
    with an iterative Tarjan low-link pass, which is exact and O(V+E).
    """
    n = mol.natoms
    adj: Dict[int, List[Tuple[int, int]]] = {}
    for k, b in enumerate(bonds):
        adj.setdefault(b.i, []).append((b.j, k))
        adj.setdefault(b.j, []).append((b.i, k))

    disc = [-1] * n
    low = [0] * n
    is_bridge = [False] * len(bonds)
    timer = 0
    for start in range(n):
        if disc[start] != -1 or start not in adj:
            continue
        stack = [(start, -1, iter(adj.get(start, ())))]
        disc[start] = low[start] = timer
        timer += 1
        while stack:
            u, pe, it = stack[-1]
            advanced = False
            for v, ek in it:
                if ek == pe:
                    continue
                if disc[v] == -1:
                    disc[v] = low[v] = timer
                    timer += 1
                    stack.append((v, ek, iter(adj.get(v, ()))))
                    advanced = True
                    break
                low[u] = min(low[u], disc[v])
            if not advanced:
                stack.pop()
                if stack:
                    p, ppe, _ = stack[-1]
                    low[p] = min(low[p], low[u])
                    if low[u] > disc[p]:
                        is_bridge[pe] = True
    for k, b in enumerate(bonds):
        in_ring = not is_bridge[k]
        if b.kind == BOND_AROMATIC and not in_ring:
            b.kind = BOND_PARTIAL


def parse_bond_edits(text: str, natoms: int) -> Tuple[List[Tuple[int, int, str]],
                                                      List[Tuple[int, int]]]:
    """Parse the manual bond-override mini-language used by the UI.

    ``+12-14 double``  add a bond   |   ``-3-9``  remove a bond
    Indices are 1-based in the UI and converted to 0-based here.
    """
    add: List[Tuple[int, int, str]] = []
    remove: List[Tuple[int, int]] = []
    for raw in re.split(r"[;\n,]", text or ""):
        tok = raw.strip()
        if not tok:
            continue
        m = re.match(r"^([+-])\s*(\d+)\s*[-: ]\s*(\d+)\s*(\w+)?$", tok)
        if not m:
            continue
        sign, a, b, kind = m.group(1), int(m.group(2)) - 1, int(m.group(3)) - 1, m.group(4)
        if not (0 <= a < natoms and 0 <= b < natoms) or a == b:
            continue
        if sign == "+":
            k = (kind or BOND_SINGLE).lower()
            add.append((a, b, k if k in BOND_KINDS else BOND_SINGLE))
        else:
            remove.append((a, b))
    return add, remove


def apply_bond_edits(mol: Molecule, bonds: List[Bond], text: str) -> List[Bond]:
    add, remove = parse_bond_edits(text, mol.natoms)
    rem = {(min(a, b), max(a, b)) for a, b in remove}
    out = [b for b in bonds if b.key() not in rem]
    have = {b.key() for b in out}
    for a, b, kind in add:
        k = (min(a, b), max(a, b))
        if k in have:
            for bd in out:
                if bd.key() == k:
                    bd.kind = kind
                    bd.source = "manual"
            continue
        length = float(np.linalg.norm(mol.coords[a] - mol.coords[b]))
        order = {BOND_DOUBLE: 2.0, BOND_TRIPLE: 3.0, BOND_AROMATIC: 1.5}.get(kind, 1.0)
        out.append(Bond(a, b, order, kind, length, "manual"))
        have.add(k)
    return out


# ---------------------------------------------------------------------------
# Orientation
# ---------------------------------------------------------------------------
def inertia_axes(mol: Molecule, mass_weighted: bool = True
                 ) -> Tuple[np.ndarray, np.ndarray]:
    """Principal axes of the (optionally mass-weighted) inertia tensor.

    Returns ``(eigenvalues, axes)`` with ``axes[k]`` the k-th principal axis as
    a row vector, sorted from the *smallest* moment (the long molecular axis)
    to the largest.
    """
    w = mol.masses() if mass_weighted else np.ones(mol.natoms)
    if w.sum() <= 0:
        w = np.ones(mol.natoms)
    c = (mol.coords * w[:, None]).sum(axis=0) / w.sum()
    r = mol.coords - c
    I = np.zeros((3, 3))
    for wi, ri in zip(w, r):
        I += wi * (np.dot(ri, ri) * np.eye(3) - np.outer(ri, ri))
    vals, vecs = np.linalg.eigh(I)
    order = np.argsort(vals)
    axes = vecs[:, order].T
    # Right-handed and sign-stable: fix the sign so the atom furthest from the
    # centre has a positive projection on each axis.  Without this, tiny
    # numerical changes flip a molecule between frames of a series.
    for k in range(3):
        proj = r @ axes[k]
        if proj[np.argmax(np.abs(proj))] < 0:
            axes[k] = -axes[k]
    if np.linalg.det(axes) < 0:
        axes[2] = -axes[2]
    return vals[order], axes


def orientation_matrix(mol: Molecule, mode: str = "principal",
                       mass_weighted: bool = True) -> np.ndarray:
    """A 3x3 rotation taking molecular coordinates into the view frame.

    ``principal``  long axis -> +X, second -> +Y  (good for elongated ligands)
    ``plane``      best-fit plane **facing the default front camera**: the
                   plane normal is mapped to -Y, which is the direction the
                   front view looks along, so a square-planar complex or an
                   aromatic ligand is seen face-on rather than edge-on.
    ``none``       identity

    The returned matrix ``R`` is applied as ``new = (old - centre) @ R.T``, so
    ``R[k]`` is the old-frame direction that becomes the new k-th axis.
    """
    if mode == "none" or mol.natoms < 3:
        return np.eye(3)
    if mode == "plane":
        c = mol.centroid()
        r = mol.coords - c
        _u, _s, vt = np.linalg.svd(r, full_matrices=True)
        in_plane_major, in_plane_minor, normal = vt[0], vt[1], vt[2]
        # new X = longest in-plane axis, new Y = -normal (towards the camera),
        # new Z completes a right-handed frame.
        ex = in_plane_major
        ey = -normal
        ez = np.cross(ex, ey)
        n = np.linalg.norm(ez)
        if n < 1e-12:
            return np.eye(3)
        ez /= n
        R = np.vstack([ex, ey, ez])
        # Sign stability: keep the most distant atom on the +X side so tiny
        # numerical changes cannot flip a molecule between series members.
        proj = r @ R[0]
        if proj.size and proj[np.argmax(np.abs(proj))] < 0:
            R[0] = -R[0]
            R[2] = -R[2]
        if np.linalg.det(R) < 0:
            R[2] = -R[2]
        return R
    _, axes = inertia_axes(mol, mass_weighted=mass_weighted)
    return axes


def apply_orientation(mol: Molecule, R: np.ndarray,
                      center: Optional[np.ndarray] = None) -> Molecule:
    """Return a copy rotated by ``R`` about ``center`` (default: centroid)."""
    c = mol.centroid() if center is None else np.asarray(center, dtype=np.float64)
    out = mol.copy()
    out.coords = (mol.coords - c) @ R.T
    out.properties["orientation_center"] = [float(x) for x in c]
    out.properties["orientation_matrix"] = [[float(v) for v in row] for row in R]
    return out


def kabsch(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Optimal rotation aligning ``p`` onto ``q`` (both already centred).

    Used to lock one orientation across a compound series: align every member
    to the reference by its common substructure, so lobes and viewpoints are
    comparable frame to frame.
    """
    h = p.T @ q
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    dmat = np.diag([1.0, 1.0, d])
    return vt.T @ dmat @ u.T


def align_to_reference(mol: Molecule, reference: Molecule,
                       indices: Optional[Sequence[int]] = None
                       ) -> Tuple[Molecule, float]:
    """Rigid-body align ``mol`` onto ``reference``; returns (aligned, rmsd)."""
    if indices is None:
        n = min(mol.natoms, reference.natoms)
        idx = [i for i in range(n) if mol.numbers[i] == reference.numbers[i]]
    else:
        idx = list(indices)
    if len(idx) < 3:
        return mol.copy(), float("inf")
    p = mol.coords[idx] - mol.coords[idx].mean(axis=0)
    q = reference.coords[idx] - reference.coords[idx].mean(axis=0)
    R = kabsch(p, q)
    out = mol.copy()
    out.coords = (mol.coords - mol.coords[idx].mean(axis=0)) @ R.T \
        + reference.coords[idx].mean(axis=0)
    d = np.linalg.norm(out.coords[idx] - reference.coords[idx], axis=1)
    return out, float(np.sqrt(np.mean(d * d)))
