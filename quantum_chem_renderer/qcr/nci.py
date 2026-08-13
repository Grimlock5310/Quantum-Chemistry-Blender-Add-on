"""Non-covalent interaction (NCI / RDG) analysis.

Inputs are the two cubes produced by Multiwfn (menu 20 -> 1 -> post-process
"output cube files"), NCIPLOT (``*-grad.cube`` / ``*-dens.cube``) or Critic2:

* the **reduced density gradient**  s(r) = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3))
* the **signed density**            sign(lambda2) * rho

The figure is an isosurface of *s* coloured by sign(lambda2)*rho.  Two cutoffs
matter and both are exposed:

``rdg_isovalue``    the surface value of s (0.5 a.u. is the usual choice)
``density_cutoff``  |sign(lambda2)rho| above which the surface is suppressed,
                    because at high density the RDG surface degenerates into
                    the covalent bonding region and is not an NCI feature
                    (0.05 a.u. is the NCIPLOT default)

Suppression is done by pushing s to a large value where the cutoff is
exceeded, so the isosurface simply does not form there.  The alternative --
extracting everywhere and hiding faces afterwards -- leaves ragged open edges.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .cube import Grid
from .grids import check_grids, resample_onto

#: NCIPLOT convention for the colour scale, in atomic units.
DEFAULT_COLOR_RANGE = (-0.035, 0.035)
DEFAULT_RDG_ISOVALUE = 0.5
DEFAULT_DENSITY_CUTOFF = 0.05

INTERACTION_BANDS = (
    (-1.0, -0.015, "Strong attractive (hydrogen bond, halogen bond)"),
    (-0.015, 0.015, "Weak / van der Waals dispersion"),
    (0.015, 1.0, "Repulsive (steric clash)"),
)


class NCIData:
    """A matched RDG / signed-density pair on a common lattice."""

    def __init__(self, rdg: Grid, signed_density: Grid,
                 provenance: Optional[Dict[str, object]] = None):
        self.rdg = rdg
        self.signed_density = signed_density
        self.provenance: Dict[str, object] = provenance or {}

    @property
    def shape(self):
        return self.rdg.shape

    def stats(self) -> Dict[str, object]:
        return {"rdg": self.rdg.stats(), "signed_density": self.signed_density.stats()}


def prepare(rdg: Grid, signed_density: Grid, tol: float = 1e-4
            ) -> Tuple[NCIData, Dict[str, object]]:
    """Verify the two cubes share a lattice, resampling the signed density
    onto the RDG lattice if not."""
    comp = check_grids(rdg, signed_density, tol=tol)
    prov: Dict[str, object] = {"grid_check": comp.as_dict()}
    if not comp.ok:
        raise ValueError(
            "The RDG and sign(lambda2)rho cubes are not compatible: "
            + "; ".join(comp.blocking))
    if comp.resample_required:
        signed_density, rec = resample_onto(signed_density, rdg)
        prov["resampling"] = rec
    return NCIData(rdg, signed_density, prov), prov


def masked_rdg(data: NCIData, density_cutoff: float = DEFAULT_DENSITY_CUTOFF,
               large: float = 1.0e3) -> Grid:
    """RDG field with the high-density (covalent) region suppressed."""
    s = data.rdg.data.copy()
    mask = np.abs(data.signed_density.data) > float(density_cutoff)
    s[mask] = large
    return data.rdg.copy_with(s)


def surface_colors(vertices: np.ndarray, data: NCIData,
                   vmin: float = DEFAULT_COLOR_RANGE[0],
                   vmax: float = DEFAULT_COLOR_RANGE[1],
                   cmap: str = "nci_cb") -> Tuple[np.ndarray, np.ndarray]:
    """Sample sign(lambda2)rho at surface vertices and map it to colour.

    Returns ``(values, rgb)``; the raw values are kept so the legend can quote
    the true range present on the surface, not just the clamp limits.
    """
    from . import colormaps
    vals = data.signed_density.interpolate(vertices, mode="nearest")
    rgb = colormaps.map_values(vals, vmin, vmax, cmap)
    return vals, rgb


def scatter_data(data: NCIData, rdg_max: float = 2.0,
                 density_cutoff: float = 0.2,
                 max_points: int = 400000,
                 rng_seed: int = 0) -> Tuple[np.ndarray, np.ndarray]:
    """Points for the RDG vs sign(lambda2)rho scatter plot.

    Sub-sampled deterministically (fixed seed) so that the same cube always
    yields the same figure.
    """
    s = data.rdg.data.ravel()
    r = data.signed_density.data.ravel()
    m = np.isfinite(s) & np.isfinite(r) & (s <= rdg_max) & \
        (np.abs(r) <= density_cutoff)
    x, y = r[m], s[m]
    if x.size > max_points:
        rng = np.random.default_rng(rng_seed)
        idx = rng.choice(x.size, size=max_points, replace=False)
        idx.sort()
        x, y = x[idx], y[idx]
    return x, y


def classify_range(vmin: float, vmax: float) -> List[Dict[str, object]]:
    """Legend bands with their physical meaning."""
    out = []
    for lo, hi, label in INTERACTION_BANDS:
        out.append({"from": max(lo, vmin), "to": min(hi, vmax), "label": label})
    return out


def volume_by_band(data: NCIData, rdg_isovalue: float = DEFAULT_RDG_ISOVALUE,
                   density_cutoff: float = DEFAULT_DENSITY_CUTOFF
                   ) -> Dict[str, float]:
    """Voxel volume below the RDG isosurface, split by interaction band.

    A rough but reproducible quantification to put next to the picture.
    """
    s = data.rdg.data
    r = data.signed_density.data
    inside = (s < rdg_isovalue) & (np.abs(r) <= density_cutoff)
    vv = data.rdg.voxel_volume
    out: Dict[str, float] = {}
    for lo, hi, label in INTERACTION_BANDS:
        m = inside & (r >= lo) & (r < hi)
        out[label] = float(m.sum()) * vv
    out["total"] = float(inside.sum()) * vv
    return out


def identify_cube_roles(headers: Sequence[Dict[str, object]],
                        names: Sequence[str]) -> Dict[str, Optional[int]]:
    """Guess which of a set of cubes is the RDG and which the signed density.

    Uses filename hints first (``RDG``, ``grad``, ``sign``, ``dens``) and falls
    back to value statistics: the RDG field is non-negative with a long tail
    to large values, the signed density straddles zero with |values| < ~1.
    """
    roles: Dict[str, Optional[int]] = {"rdg": None, "signed_density": None}
    for i, nm in enumerate(names):
        low = nm.lower()
        if roles["rdg"] is None and ("rdg" in low or "grad" in low
                                     or "func2" in low):
            roles["rdg"] = i
        if roles["signed_density"] is None and (
                "sign" in low or "lambda" in low or "dens" in low
                or "func1" in low):
            roles["signed_density"] = i
    return roles


def role_from_statistics(grid: Grid) -> str:
    """Classify a single cube as ``rdg`` or ``signed_density`` from its values.

    The discriminator is the **sign distribution**, not the magnitude: the
    reduced density gradient is non-negative everywhere, while sign(lambda2)rho
    straddles zero with roughly half its voxels negative.

    Magnitude is only a secondary check, and it must be a robust percentile.
    At a nucleus sign(lambda2)rho reaches several hundred atomic units, so a
    test on the absolute maximum misclassifies every real Multiwfn cube -- as
    the integration test against real data demonstrated.
    """
    d = grid.data
    finite = d[np.isfinite(d)]
    if finite.size == 0:
        return "unknown"
    frac_neg = float((finite < 0).mean())
    typical = float(np.percentile(np.abs(finite), 99.0))
    if frac_neg < 0.001:
        return "rdg"
    if frac_neg > 0.05 and typical < 5.0:
        return "signed_density"
    return "unknown"
