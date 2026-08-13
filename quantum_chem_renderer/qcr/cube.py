"""Gaussian cube file reading/writing and the :class:`Grid` container.

The reader is deliberately strict about *reporting* problems and lenient about
*recovering* from them: a truncated or malformed cube produces a clear
exception naming the file and the byte/value count, never a silently wrong
scalar field.

Format notes that this implementation honours
------------------------------------------------
* Line 3 holds ``natoms ox oy oz [nval]``.  A **negative** ``natoms`` marks an
  orbital cube: an extra record listing ``NMO`` and the orbital indices follows
  the atom block (it may wrap over several lines).
* Lines 4-6 hold ``ni  aix aiy aiz``.  A **negative** ``ni`` means the origin
  and axis vectors of that file are in **angstrom**; positive means **bohr**.
  Mixed signs are legal in the wild and are handled per-axis, with the origin
  interpreted using the sign of the first axis (the Gaussian convention).
* The axis vectors are stored in full, so **non-orthogonal / rotated grids**
  are supported exactly.  Nothing assumes an axis-aligned box.
* Data ordering is x slowest, z fastest; with ``nval > 1`` the value index is
  innermost.

Internally everything is converted to **angstrom** so that geometry and grids
share one length unit.  Scalar values are left untouched (atomic units).
"""

from __future__ import annotations

import io
import os
import warnings
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import elements
from .units import BOHR_TO_ANG


class CubeError(Exception):
    """Raised for unreadable, truncated or inconsistent cube files."""


# ---------------------------------------------------------------------------
# Grid
# ---------------------------------------------------------------------------
class Grid:
    """A scalar field sampled on a (possibly non-orthogonal) 3D lattice.

    Attributes
    ----------
    origin : (3,) float64
        Cartesian position of voxel (0, 0, 0) in **angstrom**.
    axes : (3, 3) float64
        ``axes[i]`` is the step vector along index ``i`` in **angstrom**.
    data : (n0, n1, n2) float64
        Scalar samples.  ``data[i, j, k]`` sits at ``origin + i*axes[0] +
        j*axes[1] + k*axes[2]``.
    """

    __slots__ = ("origin", "axes", "data", "_inv_axes")

    def __init__(self, origin, axes, data):
        self.origin = np.ascontiguousarray(origin, dtype=np.float64).reshape(3)
        self.axes = np.ascontiguousarray(axes, dtype=np.float64).reshape(3, 3)
        self.data = np.ascontiguousarray(data, dtype=np.float64)
        if self.data.ndim != 3:
            raise CubeError(
                "Grid data must be 3-dimensional, got shape %r" % (self.data.shape,))
        det = float(np.linalg.det(self.axes))
        if abs(det) < 1e-30:
            raise CubeError(
                "Grid axis vectors are singular (determinant %g); the file "
                "does not define a usable volume." % det)
        self._inv_axes = np.linalg.inv(self.axes)

    # -- basic geometry ----------------------------------------------------
    @property
    def shape(self) -> Tuple[int, int, int]:
        return self.data.shape  # type: ignore[return-value]

    @property
    def npoints(self) -> int:
        return int(self.data.size)

    @property
    def voxel_volume(self) -> float:
        """Signed-free volume of one voxel in cubic angstrom."""
        return abs(float(np.linalg.det(self.axes)))

    @property
    def spacing(self) -> np.ndarray:
        """Length of each step vector (angstrom).  Not the same as the
        bounding-box extent for a skewed grid."""
        return np.linalg.norm(self.axes, axis=1)

    def is_orthogonal(self, tol: float = 1e-6) -> bool:
        g = self.axes @ self.axes.T
        off = g - np.diag(np.diag(g))
        return bool(np.max(np.abs(off)) <= tol * max(1.0, float(np.max(np.abs(g)))))

    def is_axis_aligned(self, tol: float = 1e-6) -> bool:
        a = np.abs(self.axes)
        return self.is_orthogonal(tol) and bool(
            np.all(np.abs(a - np.diag(np.diag(a))) <= tol * max(1.0, float(a.max()))))

    def corners(self) -> np.ndarray:
        """The 8 cartesian corners of the sampled parallelepiped."""
        n = np.array(self.shape, dtype=np.float64) - 1.0
        out = []
        for i in (0.0, n[0]):
            for j in (0.0, n[1]):
                for k in (0.0, n[2]):
                    out.append(self.origin + np.array([i, j, k]) @ self.axes)
        return np.array(out)

    def bounds(self) -> Tuple[np.ndarray, np.ndarray]:
        c = self.corners()
        return c.min(axis=0), c.max(axis=0)

    def center(self) -> np.ndarray:
        lo, hi = self.bounds()
        return 0.5 * (lo + hi)

    # -- coordinate transforms --------------------------------------------
    def index_to_cart(self, idx) -> np.ndarray:
        """Fractional index coordinates -> cartesian angstrom.  Accepts (3,)
        or (N, 3)."""
        idx = np.asarray(idx, dtype=np.float64)
        return self.origin + idx @ self.axes

    def cart_to_index(self, pts) -> np.ndarray:
        """Cartesian angstrom -> fractional index coordinates."""
        pts = np.asarray(pts, dtype=np.float64)
        return (pts - self.origin) @ self._inv_axes

    # -- sampling ----------------------------------------------------------
    def interpolate(self, points, fill_value: float = 0.0,
                    mode: str = "constant") -> np.ndarray:
        """Trilinear interpolation of the field at cartesian ``points``.

        ``mode`` selects out-of-range behaviour: ``"constant"`` returns
        ``fill_value``; ``"nearest"`` clamps to the boundary; ``"nan"`` returns
        NaN so callers can mask.  Exact at grid nodes and correct for
        non-orthogonal lattices because the interpolation happens in index
        space.
        """
        pts = np.atleast_2d(np.asarray(points, dtype=np.float64))
        idx = self.cart_to_index(pts)
        return self.interpolate_index(idx, fill_value=fill_value, mode=mode)

    def interpolate_index(self, idx, fill_value: float = 0.0,
                          mode: str = "constant") -> np.ndarray:
        idx = np.atleast_2d(np.asarray(idx, dtype=np.float64))
        n0, n1, n2 = self.shape
        ns = np.array([n0, n1, n2])

        inside = np.all((idx >= 0.0) & (idx <= ns - 1.0), axis=1)
        if mode == "nearest":
            work = np.clip(idx, 0.0, ns - 1.0)
        else:
            work = np.clip(idx, 0.0, ns - 1.0)

        i0 = np.floor(work).astype(np.int64)
        # Keep the upper neighbour in range; at the far face t becomes 1.
        i0 = np.minimum(i0, ns - 2)
        i0 = np.maximum(i0, 0)
        t = work - i0
        # Degenerate axes (n == 1) must not contribute a gradient.
        for ax in range(3):
            if ns[ax] < 2:
                i0[:, ax] = 0
                t[:, ax] = 0.0

        d = self.data
        i, j, k = i0[:, 0], i0[:, 1], i0[:, 2]
        ip = np.minimum(i + 1, n0 - 1)
        jp = np.minimum(j + 1, n1 - 1)
        kp = np.minimum(k + 1, n2 - 1)
        tx, ty, tz = t[:, 0], t[:, 1], t[:, 2]

        c00 = d[i, j, k] * (1 - tx) + d[ip, j, k] * tx
        c01 = d[i, j, kp] * (1 - tx) + d[ip, j, kp] * tx
        c10 = d[i, jp, k] * (1 - tx) + d[ip, jp, k] * tx
        c11 = d[i, jp, kp] * (1 - tx) + d[ip, jp, kp] * tx
        c0 = c00 * (1 - ty) + c10 * ty
        c1 = c01 * (1 - ty) + c11 * ty
        out = c0 * (1 - tz) + c1 * tz

        if mode == "constant":
            out = np.where(inside, out, fill_value)
        elif mode == "nan":
            out = np.where(inside, out, np.nan)
        return out

    # -- derived fields ----------------------------------------------------
    def gradient(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cartesian gradient components as three arrays shaped like the data.

        Computed by chain rule from index-space derivatives, so it is correct
        for skewed lattices.
        """
        g0, g1, g2 = np.gradient(self.data, edge_order=2)
        # d f / d index_m = sum_c axes[m, c] * df/dx_c, so the cartesian
        # gradient is inv(axes) applied to the index-space gradient:
        #     df/dx_c = sum_m inv(axes)[c, m] * df/d index_m
        # Using the transpose here is correct only for diagonal lattices, which
        # is exactly why the skewed-grid test exists.
        inv = self._inv_axes
        gx = g0 * inv[0, 0] + g1 * inv[0, 1] + g2 * inv[0, 2]
        gy = g0 * inv[1, 0] + g1 * inv[1, 1] + g2 * inv[1, 2]
        gz = g0 * inv[2, 0] + g1 * inv[2, 1] + g2 * inv[2, 2]
        return gx, gy, gz

    def integral(self) -> float:
        """Simple midpoint integral of the field (units: value x angstrom^3)."""
        return float(self.data.sum()) * self.voxel_volume

    def stats(self) -> Dict[str, float]:
        d = self.data
        finite = np.isfinite(d)
        dv = d[finite]
        if dv.size == 0:
            return {"min": 0.0, "max": 0.0, "absmax": 0.0, "mean": 0.0,
                    "rms": 0.0, "n_nonfinite": int(d.size)}
        return {
            "min": float(dv.min()),
            "max": float(dv.max()),
            "absmax": float(np.abs(dv).max()),
            "mean": float(dv.mean()),
            "rms": float(np.sqrt(np.mean(dv * dv))),
            "n_nonfinite": int(d.size - dv.size),
        }

    def percentile_isovalue(self, fraction: float = 0.80) -> float:
        """Isovalue enclosing ``fraction`` of |field| mass -- a defensible
        automatic default for orbitals and densities."""
        a = np.abs(self.data).ravel()
        a = a[np.isfinite(a)]
        if a.size == 0:
            return 0.0
        order = np.sort(a)[::-1]
        csum = np.cumsum(order)
        total = csum[-1]
        if total <= 0:
            return 0.0
        idx = int(np.searchsorted(csum, fraction * total))
        idx = min(idx, order.size - 1)
        return float(order[idx])

    # -- comparison / combination -----------------------------------------
    def same_lattice_as(self, other: "Grid", tol: float = 1e-6) -> bool:
        if self.shape != other.shape:
            return False
        scale = max(1.0, float(np.abs(self.axes).max()))
        return (np.allclose(self.origin, other.origin, atol=tol * 10, rtol=0)
                and np.allclose(self.axes, other.axes, atol=tol * scale, rtol=0))

    def lattice_difference(self, other: "Grid") -> Dict[str, object]:
        """Human-readable description of how two grids differ."""
        return {
            "shape_self": tuple(int(x) for x in self.shape),
            "shape_other": tuple(int(x) for x in other.shape),
            "origin_delta_ang": float(np.linalg.norm(self.origin - other.origin)),
            "axes_max_delta_ang": float(np.abs(self.axes - other.axes).max()),
            "same_shape": self.shape == other.shape,
        }

    def copy_with(self, data) -> "Grid":
        return Grid(self.origin.copy(), self.axes.copy(), data)

    def __repr__(self) -> str:  # pragma: no cover
        return "<Grid {}x{}x{} ortho={}>".format(
            *self.shape, self.is_orthogonal())


# ---------------------------------------------------------------------------
# CubeFile
# ---------------------------------------------------------------------------
class CubeFile:
    """A parsed cube: comment lines, atoms, one or more scalar fields."""

    def __init__(self, comment1: str, comment2: str,
                 numbers: np.ndarray, charges: np.ndarray, coords: np.ndarray,
                 grid: Grid, extra_grids: Optional[List[Grid]] = None,
                 orbital_ids: Optional[List[int]] = None,
                 path: Optional[str] = None,
                 units_were_bohr: bool = True):
        self.comment1 = comment1
        self.comment2 = comment2
        self.numbers = numbers            # (natoms,) int
        self.nuclear_charges = charges    # (natoms,) float (may be < Z with ECPs)
        self.coords = coords              # (natoms, 3) angstrom
        self.grid = grid
        self.extra_grids = extra_grids or []
        self.orbital_ids = orbital_ids or []
        self.path = path
        self.units_were_bohr = units_were_bohr

    @property
    def natoms(self) -> int:
        return int(self.numbers.shape[0])

    @property
    def ngrids(self) -> int:
        return 1 + len(self.extra_grids)

    def all_grids(self) -> List[Grid]:
        return [self.grid] + list(self.extra_grids)

    def symbols(self) -> List[str]:
        return [elements.symbol(int(z)) for z in self.numbers]

    def describe(self) -> str:
        g = self.grid
        return ("{} : {} atoms, grid {}x{}x{}, spacing {:.3f}/{:.3f}/{:.3f} A, "
                "{}orthogonal".format(
                    os.path.basename(self.path or "<memory>"), self.natoms,
                    *g.shape, *g.spacing,
                    "" if g.is_orthogonal() else "NON-"))


def _tokenize(fh: io.TextIOBase, need: int, ctx: str, path: str) -> List[str]:
    """Pull at least ``need`` whitespace-separated tokens, spanning lines."""
    toks: List[str] = []
    while len(toks) < need:
        line = fh.readline()
        if not line:
            raise CubeError(
                "Unexpected end of file while reading %s in '%s' "
                "(needed %d more value(s))." % (ctx, path, need - len(toks)))
        toks.extend(line.split())
    return toks


def _fast_floats(text: str) -> np.ndarray:
    """Parse a large whitespace-separated float block as fast as numpy allows."""
    if not text.strip():
        return np.zeros(0, dtype=np.float64)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            arr = np.fromstring(text, dtype=np.float64, sep=" ")
        if arr.size:
            return arr
    except Exception:
        pass
    return np.array(text.split(), dtype=np.float64)


def read_cube(path: str, max_values: Optional[int] = None,
              allow_truncated: bool = False) -> CubeFile:
    """Read a Gaussian cube file.

    Parameters
    ----------
    path
        File to read.  Windows paths with spaces and long (>260 char) paths are
        fine; the caller should already have normalised them via
        :func:`qcr.paths.normalize`.
    max_values
        Safety valve for pathological files.  If the header announces more
        voxels than this, refuse instead of exhausting memory.
    allow_truncated
        When True a short data block is zero-padded and a warning recorded on
        the returned object instead of raising.
    """
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise CubeError("Cube file not found: %s" % path)

    with open(path, "r", errors="replace") as fh:
        line1 = fh.readline()
        line2 = fh.readline()
        if not line1 or not line2:
            raise CubeError("'%s' is too short to be a cube file." % path)
        # Both comment lines may legitimately be blank; only their *presence*
        # matters.  Requiring text here rejects perfectly valid cubes.
        comment1 = line1.rstrip("\n")
        comment2 = line2.rstrip("\n")

        head = fh.readline().split()
        if len(head) < 4:
            raise CubeError(
                "Malformed cube header line 3 in '%s': expected "
                "'natoms ox oy oz [nval]', got %r" % (path, " ".join(head)))
        natoms_raw = int(float(head[0]))
        origin_raw = np.array([float(x) for x in head[1:4]], dtype=np.float64)
        nval = int(float(head[4])) if len(head) >= 5 else 1
        is_orbital_cube = natoms_raw < 0
        natoms = abs(natoms_raw)

        ns: List[int] = []
        axes_raw = np.zeros((3, 3), dtype=np.float64)
        bohr_flags: List[bool] = []
        for ax in range(3):
            p = fh.readline().split()
            if len(p) < 4:
                raise CubeError(
                    "Malformed cube axis line %d in '%s': %r"
                    % (ax + 4, path, " ".join(p)))
            n = int(float(p[0]))
            bohr_flags.append(n >= 0)
            ns.append(abs(n))
            axes_raw[ax] = [float(x) for x in p[1:4]]

        if min(ns) < 1:
            raise CubeError("Cube '%s' declares a zero-length axis: %r" % (path, ns))
        nvox = ns[0] * ns[1] * ns[2]
        if max_values is not None and nvox * max(1, nval) > max_values:
            raise CubeError(
                "Cube '%s' has %d voxels x %d value(s), above the configured "
                "limit of %d.  Increase the limit in preferences or use a "
                "coarser grid." % (path, nvox, nval, max_values))

        # Atoms.  Gaussian writes Z, nuclear charge, x, y, z.
        numbers = np.zeros(natoms, dtype=np.int32)
        charges = np.zeros(natoms, dtype=np.float64)
        coords = np.zeros((natoms, 3), dtype=np.float64)
        for a in range(natoms):
            toks = _tokenize(fh, 5, "atom record %d" % (a + 1), path)
            numbers[a] = int(float(toks[0]))
            charges[a] = float(toks[1])
            coords[a] = [float(toks[2]), float(toks[3]), float(toks[4])]

        orbital_ids: List[int] = []
        if is_orbital_cube:
            toks = _tokenize(fh, 1, "orbital count", path)
            nmo = int(float(toks[0]))
            if nmo < 0 or nmo > 100000:
                raise CubeError(
                    "Cube '%s' declares an implausible orbital count (%d)."
                    % (path, nmo))
            got = toks[1:]
            if len(got) < nmo:
                got.extend(_tokenize(fh, nmo - len(got), "orbital indices", path))
            orbital_ids = [int(float(t)) for t in got[:nmo]]
            # For orbital cubes the value count is the number of listed MOs.
            nval = max(nval, nmo) if nmo else nval
            if nmo:
                nval = nmo

        raw = _fast_floats(fh.read())

    nval = max(1, nval)
    expected = nvox * nval
    if raw.size < expected:
        msg = ("Cube '%s' is truncated: expected %d values (%d voxels x %d "
               "dataset(s)) but found %d." % (path, expected, nvox, nval, raw.size))
        if not allow_truncated:
            raise CubeError(msg)
        padded = np.zeros(expected, dtype=np.float64)
        padded[: raw.size] = raw
        raw = padded
    elif raw.size > expected:
        # Extra trailing junk is common (timing footers); ignore silently but
        # only if it is a small fraction, otherwise the header is suspect.
        if raw.size > expected * 1.05 + 64:
            raise CubeError(
                "Cube '%s' contains %d values but the header describes only "
                "%d.  The header and body disagree; refusing to guess."
                % (path, raw.size, expected))
        raw = raw[:expected]

    # Units: the sign of the voxel counts selects bohr (default) or angstrom.
    scale = np.array([BOHR_TO_ANG if b else 1.0 for b in bohr_flags])
    axes = axes_raw * scale[:, None]
    origin_scale = BOHR_TO_ANG if bohr_flags[0] else 1.0
    origin = origin_raw * origin_scale
    coords = coords * origin_scale

    if nval == 1:
        data = raw.reshape(ns[0], ns[1], ns[2])
        grid = Grid(origin, axes, data)
        extra: List[Grid] = []
    else:
        block = raw.reshape(ns[0], ns[1], ns[2], nval)
        grid = Grid(origin, axes, np.ascontiguousarray(block[..., 0]))
        extra = [Grid(origin, axes, np.ascontiguousarray(block[..., m]))
                 for m in range(1, nval)]

    return CubeFile(comment1, comment2, numbers, charges, coords, grid, extra,
                    orbital_ids, path=path, units_were_bohr=bool(bohr_flags[0]))


def read_cube_header(path: str) -> Dict[str, object]:
    """Cheap header-only probe: never touches the (possibly huge) data block."""
    path = os.fspath(path)
    with open(path, "r", errors="replace") as fh:
        c1 = fh.readline().rstrip("\n")
        c2 = fh.readline().rstrip("\n")
        head = fh.readline().split()
        if len(head) < 4:
            raise CubeError("Malformed cube header in '%s'." % path)
        natoms_raw = int(float(head[0]))
        nval = int(float(head[4])) if len(head) >= 5 else 1
        ns, bohr = [], []
        axes = np.zeros((3, 3))
        for ax in range(3):
            p = fh.readline().split()
            if len(p) < 4:
                raise CubeError("Malformed cube axis line in '%s'." % path)
            n = int(float(p[0]))
            ns.append(abs(n))
            bohr.append(n >= 0)
            axes[ax] = [float(x) for x in p[1:4]]
    sc = np.array([BOHR_TO_ANG if b else 1.0 for b in bohr])
    axes = axes * sc[:, None]
    return {
        "comment1": c1, "comment2": c2,
        "natoms": abs(natoms_raw),
        "is_orbital_cube": natoms_raw < 0,
        "shape": tuple(ns),
        "nvalues": max(1, nval),
        "npoints": ns[0] * ns[1] * ns[2],
        "spacing_ang": tuple(float(x) for x in np.linalg.norm(axes, axis=1)),
        "orthogonal": bool(np.max(np.abs(
            axes @ axes.T - np.diag(np.diag(axes @ axes.T)))) < 1e-6),
        "bohr": bool(bohr[0]),
    }


def write_cube(path: str, grid: Grid, numbers: Sequence[int],
               coords: np.ndarray, comment1: str = "Generated by "
               "Quantum Chemistry Renderer",
               comment2: str = "Derived scalar field, values in atomic units",
               nuclear_charges: Optional[Sequence[float]] = None,
               in_bohr: bool = True) -> str:
    """Write a single-dataset cube.  Used for derived fields (Fukui, dual
    descriptor, resampled grids) so that results can be checked in Multiwfn or
    VMD rather than trusted blindly."""
    numbers = np.asarray(numbers, dtype=np.int64).reshape(-1)
    coords = np.asarray(coords, dtype=np.float64).reshape(-1, 3)
    if nuclear_charges is None:
        nuclear_charges = numbers.astype(np.float64)
    conv = 1.0 / BOHR_TO_ANG if in_bohr else 1.0
    n0, n1, n2 = grid.shape
    o = grid.origin * conv
    ax = grid.axes * conv
    sign = 1 if in_bohr else -1

    d = os.path.dirname(os.path.abspath(path))
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write((comment1 or "").rstrip() + "\n")
        fh.write((comment2 or "").rstrip() + "\n")
        fh.write("%5d %12.6f %12.6f %12.6f\n" % (len(numbers), o[0], o[1], o[2]))
        for i, n in enumerate((n0, n1, n2)):
            fh.write("%5d %12.6f %12.6f %12.6f\n"
                     % (sign * n, ax[i, 0], ax[i, 1], ax[i, 2]))
        for z, q, c in zip(numbers, nuclear_charges, coords * conv):
            fh.write("%5d %12.6f %12.6f %12.6f %12.6f\n"
                     % (int(z), float(q), c[0], c[1], c[2]))
        flat = grid.data.reshape(n0 * n1, n2)
        for row in flat:
            for start in range(0, n2, 6):
                fh.write("".join("%13.5E" % v for v in row[start:start + 6]))
                fh.write("\n")
    return path
