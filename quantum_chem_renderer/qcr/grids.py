"""Grid compatibility checking, resampling and algebra.

Everything that combines two scalar fields (Fukui functions, difference
densities, ESP-on-density mapping, NCI colouring) goes through this module so
that *no* subtraction of incompatible arrays can happen silently.  Every
resampling operation returns a record that the project manifest stores.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .cube import CubeError, Grid


class GridCompatibilityError(Exception):
    """Raised when two grids cannot be combined even after resampling."""


# ---------------------------------------------------------------------------
# Compatibility
# ---------------------------------------------------------------------------
class Compatibility:
    """Result of comparing two grids (and optionally their molecules)."""

    def __init__(self):
        self.identical_lattice = False
        self.resample_required = False
        self.blocking: List[str] = []
        self.warnings: List[str] = []
        self.details: Dict[str, object] = {}

    @property
    def ok(self) -> bool:
        return not self.blocking

    def as_dict(self) -> Dict[str, object]:
        return {
            "identical_lattice": self.identical_lattice,
            "resample_required": self.resample_required,
            "blocking": list(self.blocking),
            "warnings": list(self.warnings),
            "details": dict(self.details),
        }

    def __repr__(self) -> str:  # pragma: no cover
        return "<Compatibility ok=%s resample=%s warn=%d>" % (
            self.ok, self.resample_required, len(self.warnings))


def check_grids(a: Grid, b: Grid, tol: float = 1e-4) -> Compatibility:
    """Compare two lattices.

    ``tol`` is in angstrom.  Differences below it are treated as round-trip
    formatting noise (cube files carry only 6 decimals).
    """
    c = Compatibility()
    c.details.update(a.lattice_difference(b))

    if a.same_lattice_as(b, tol=tol):
        c.identical_lattice = True
        return c

    c.resample_required = True
    if a.shape != b.shape:
        c.warnings.append(
            "Grid dimensions differ: %r vs %r." % (tuple(a.shape), tuple(b.shape)))
    if not np.allclose(a.origin, b.origin, atol=tol, rtol=0):
        c.warnings.append(
            "Grid origins differ by %.4f A." % float(np.linalg.norm(a.origin - b.origin)))
    if not np.allclose(a.axes, b.axes, atol=tol, rtol=0):
        c.warnings.append(
            "Grid step vectors differ by up to %.4f A."
            % float(np.abs(a.axes - b.axes).max()))

    # Refuse if the boxes barely overlap -- resampling would be mostly fill.
    ov = overlap_fraction(a, b)
    c.details["overlap_fraction"] = ov
    if ov < 0.25:
        c.blocking.append(
            "The two grids overlap over only %.0f%% of the target volume. "
            "They almost certainly come from different geometries or boxes."
            % (100.0 * ov))
    elif ov < 0.95:
        c.warnings.append(
            "The grids overlap over %.0f%% of the target volume; "
            "non-overlapping voxels will be filled with zero." % (100.0 * ov))
    return c


def overlap_fraction(target: Grid, source: Grid) -> float:
    """Fraction of ``target`` voxel centres that fall inside ``source``."""
    n = np.array(target.shape)
    # Sample a coarse lattice of at most ~20^3 probes: cheap and sufficient.
    steps = [np.linspace(0, n[i] - 1, min(20, max(2, n[i]))) for i in range(3)]
    gi, gj, gk = np.meshgrid(*steps, indexing="ij")
    idx = np.stack([gi.ravel(), gj.ravel(), gk.ravel()], axis=1)
    cart = target.index_to_cart(idx)
    sidx = source.cart_to_index(cart)
    sn = np.array(source.shape) - 1.0
    inside = np.all((sidx >= -1e-9) & (sidx <= sn + 1e-9), axis=1)
    return float(inside.mean())


def check_molecules(numbers_a: Sequence[int], coords_a: np.ndarray,
                    numbers_b: Sequence[int], coords_b: np.ndarray,
                    rmsd_tol: float = 0.02) -> Compatibility:
    """Validate that two calculations describe the same structure in the same
    atom order -- the precondition for any density subtraction."""
    c = Compatibility()
    na, nb = list(numbers_a), list(numbers_b)
    if len(na) != len(nb):
        c.blocking.append(
            "Atom counts differ (%d vs %d)." % (len(na), len(nb)))
        return c
    if na != nb:
        n_diff = sum(1 for x, y in zip(na, nb) if x != y)
        c.blocking.append(
            "Atom ordering or composition differs in %d of %d positions. "
            "Densities may not be subtracted." % (n_diff, len(na)))
        return c
    ca = np.asarray(coords_a, dtype=np.float64)
    cb = np.asarray(coords_b, dtype=np.float64)
    d = np.linalg.norm(ca - cb, axis=1)
    rmsd = float(np.sqrt(np.mean(d * d)))
    c.details["rmsd_ang"] = rmsd
    c.details["max_atom_displacement_ang"] = float(d.max()) if d.size else 0.0
    if rmsd > rmsd_tol:
        c.warnings.append(
            "Geometries differ (RMSD %.4f A, max %.4f A). Conceptual-DFT "
            "descriptors assume a frozen geometry." % (rmsd, float(d.max())))
    if rmsd > 0.5:
        c.blocking.append(
            "Geometries differ by RMSD %.3f A -- these are different "
            "structures, not the same molecule at N/N+1/N-1." % rmsd)
    return c


# ---------------------------------------------------------------------------
# Resampling
# ---------------------------------------------------------------------------
def resample_onto(source: Grid, target: Grid, fill_value: float = 0.0,
                  chunk: int = 4_000_000) -> Tuple[Grid, Dict[str, object]]:
    """Trilinearly resample ``source`` onto the lattice of ``target``.

    Returns the new grid and a provenance record.  Processing is chunked so
    that a 200^3 target never materialises more than ~100 MB of temporaries.
    """
    n0, n1, n2 = target.shape
    total = n0 * n1 * n2
    out = np.empty(total, dtype=np.float64)

    # Build target index coordinates lazily, chunk by chunk over the flat index.
    rows_per_chunk = max(1, int(chunk // max(1, n1 * n2)))
    filled_outside = 0
    pos = 0
    for i_start in range(0, n0, rows_per_chunk):
        i_end = min(n0, i_start + rows_per_chunk)
        gi, gj, gk = np.meshgrid(
            np.arange(i_start, i_end, dtype=np.float64),
            np.arange(n1, dtype=np.float64),
            np.arange(n2, dtype=np.float64), indexing="ij")
        idx = np.stack([gi.ravel(), gj.ravel(), gk.ravel()], axis=1)
        cart = target.index_to_cart(idx)
        sidx = source.cart_to_index(cart)
        sn = np.array(source.shape) - 1.0
        inside = np.all((sidx >= 0.0) & (sidx <= sn), axis=1)
        filled_outside += int((~inside).sum())
        vals = source.interpolate_index(sidx, fill_value=fill_value,
                                        mode="constant")
        out[pos:pos + vals.size] = vals
        pos += vals.size

    grid = Grid(target.origin.copy(), target.axes.copy(),
                out.reshape(n0, n1, n2))
    record = {
        "operation": "trilinear_resample",
        "source_shape": tuple(int(x) for x in source.shape),
        "target_shape": (n0, n1, n2),
        "source_origin_ang": [float(x) for x in source.origin],
        "target_origin_ang": [float(x) for x in target.origin],
        "voxels_outside_source": filled_outside,
        "fraction_outside": float(filled_outside) / float(total),
        "fill_value": float(fill_value),
    }
    return grid, record


def align_grids(grids: Sequence[Grid], reference: int = 0,
                tol: float = 1e-4) -> Tuple[List[Grid], List[Dict[str, object]]]:
    """Bring a set of grids onto a common lattice (that of ``reference``).

    Grids already sharing the lattice are passed through untouched, so the
    common case costs nothing and no interpolation error is introduced.
    """
    ref = grids[reference]
    out: List[Grid] = []
    records: List[Dict[str, object]] = []
    for i, g in enumerate(grids):
        if i == reference or g.same_lattice_as(ref, tol=tol):
            out.append(g)
            records.append({"operation": "none", "index": i})
            continue
        comp = check_grids(ref, g, tol=tol)
        if not comp.ok:
            raise GridCompatibilityError(
                "Grid %d cannot be aligned to the reference grid: %s"
                % (i, "; ".join(comp.blocking)))
        ng, rec = resample_onto(g, ref)
        rec["index"] = i
        out.append(ng)
        records.append(rec)
    return out, records


# ---------------------------------------------------------------------------
# Algebra
# ---------------------------------------------------------------------------
def combine(grids: Sequence[Grid], coefficients: Sequence[float],
            tol: float = 1e-4) -> Tuple[Grid, List[Dict[str, object]]]:
    """Linear combination ``sum(c_i * g_i)`` after aligning all grids.

    This is the single entry point for every density difference in the
    add-on; it cannot be bypassed, which is what makes the sign conventions
    auditable.
    """
    if len(grids) != len(coefficients):
        raise GridCompatibilityError(
            "combine() got %d grids but %d coefficients."
            % (len(grids), len(coefficients)))
    if not grids:
        raise GridCompatibilityError("combine() needs at least one grid.")
    aligned, records = align_grids(grids, reference=0, tol=tol)
    acc = np.zeros(aligned[0].shape, dtype=np.float64)
    for g, c in zip(aligned, coefficients):
        if c == 0.0:
            continue
        acc += float(c) * g.data
    return aligned[0].copy_with(acc), records


def downsample(grid: Grid, factor: int) -> Grid:
    """Integer stride decimation for fast previews.

    Uses striding rather than averaging so that isosurface *positions* stay on
    true sampled values: a preview is then a genuine coarse isosurface, not a
    smoothed one that would shift lobes.
    """
    f = max(1, int(factor))
    if f == 1:
        return grid
    d = grid.data[::f, ::f, ::f]
    axes = grid.axes * f
    return Grid(grid.origin.copy(), axes, np.ascontiguousarray(d))


def auto_preview_factor(grid: Grid, target_points: int = 2_500_000) -> int:
    """Choose a decimation factor keeping previews interactive."""
    n = grid.npoints
    if n <= target_points:
        return 1
    f = int(np.ceil((n / float(target_points)) ** (1.0 / 3.0)))
    return max(1, min(f, 8))


def crop_to_points(grid: Grid, points: np.ndarray, margin_ang: float = 3.0
                   ) -> Tuple[Grid, Dict[str, int]]:
    """Trim a grid to the bounding box of ``points`` plus a margin.

    Cube files from ORCA are often much larger than the region of interest;
    cropping before marching cubes is the single biggest speed win and does
    not alter any retained voxel value.
    """
    pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    if pts.size == 0:
        return grid, {}
    idx = grid.cart_to_index(pts)
    lo = np.floor(idx.min(axis=0)).astype(int)
    hi = np.ceil(idx.max(axis=0)).astype(int)
    pad = np.ceil(margin_ang / np.maximum(grid.spacing, 1e-9)).astype(int)
    lo = np.maximum(lo - pad, 0)
    hi = np.minimum(hi + pad, np.array(grid.shape) - 1)
    if np.any(hi <= lo):
        return grid, {}
    sub = grid.data[lo[0]:hi[0] + 1, lo[1]:hi[1] + 1, lo[2]:hi[2] + 1]
    origin = grid.index_to_cart(lo.astype(np.float64))
    info = {"offset": tuple(int(x) for x in lo),
            "shape": tuple(int(x) for x in sub.shape)}
    return Grid(origin, grid.axes.copy(), np.ascontiguousarray(sub)), info


def sample_at_points(grid: Grid, points: np.ndarray,
                     mode: str = "constant", fill_value: float = 0.0
                     ) -> np.ndarray:
    """Convenience wrapper used by ESP mapping and NCI colouring."""
    return grid.interpolate(points, fill_value=fill_value, mode=mode)


def symmetric_range(values: np.ndarray, percentile: float = 98.0
                    ) -> Tuple[float, float]:
    """A robust symmetric colour range, ignoring outlier voxels."""
    v = np.asarray(values, dtype=np.float64).ravel()
    v = v[np.isfinite(v)]
    if v.size == 0:
        return (-1.0, 1.0)
    m = float(np.percentile(np.abs(v), percentile))
    if m <= 0:
        m = float(np.abs(v).max()) or 1.0
    return (-m, m)
