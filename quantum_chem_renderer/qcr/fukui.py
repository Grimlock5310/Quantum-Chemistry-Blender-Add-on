"""Fukui functions, the dual descriptor and their condensed counterparts.

Definitions (finite-difference, frozen geometry)
------------------------------------------------
    f+(r)      = rho_(N+1)(r) - rho_N(r)          nucleophilic attack
    f-(r)      = rho_N(r)     - rho_(N-1)(r)      electrophilic attack
    f0(r)      = [f+(r) + f-(r)] / 2              radical attack
    Delta f(r) = f+(r) - f-(r)                    dual descriptor

Condensed (from atomic charges q_A, note the reversed order -- a charge
*decrease* is an electron *gain*):

    f_A+ = q_A(N)   - q_A(N+1)
    f_A- = q_A(N-1) - q_A(N)

Validation
----------
``validate`` refuses to subtract densities that do not describe the same
system: it checks atom count, atom ordering, geometry RMSD, electron count,
charge and multiplicity consistency, level of theory and basis set.  Grid
mismatches are resolved by controlled resampling (recorded in the manifest),
never silently.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .cube import Grid
from .grids import (Compatibility, GridCompatibilityError, check_grids,
                    check_molecules, combine)

F_PLUS = "f_plus"
F_MINUS = "f_minus"
F_ZERO = "f_zero"
DUAL = "dual_descriptor"
FUKUI_KINDS = (F_PLUS, F_MINUS, F_ZERO, DUAL)

FUKUI_LABEL = {
    F_PLUS: "f⁺(r)  nucleophilic attack",
    F_MINUS: "f⁻(r)  electrophilic attack",
    F_ZERO: "f⁰(r)  radical attack",
    DUAL: "Δf(r)  dual descriptor",
}


class FukuiValidation:
    """Outcome of checking an (N-1, N, N+1) triple for compatibility."""

    def __init__(self):
        self.blocking: List[str] = []
        self.warnings: List[str] = []
        self.details: Dict[str, object] = {}

    @property
    def ok(self) -> bool:
        return not self.blocking

    def merge(self, comp: Compatibility, prefix: str = "") -> None:
        self.blocking.extend(prefix + b for b in comp.blocking)
        self.warnings.extend(prefix + w for w in comp.warnings)
        for k, v in comp.details.items():
            self.details[prefix.strip(": ") + "_" + k if prefix else k] = v

    def report(self) -> str:
        lines = []
        if self.blocking:
            lines.append("Cannot proceed:")
            lines.extend("  - " + b for b in self.blocking)
        if self.warnings:
            lines.append("Warnings:")
            lines.extend("  - " + w for w in self.warnings)
        if not lines:
            lines.append("All compatibility checks passed.")
        return "\n".join(lines)

    def as_dict(self) -> Dict[str, object]:
        return {"ok": self.ok, "blocking": list(self.blocking),
                "warnings": list(self.warnings), "details": dict(self.details)}


def validate(n_out=None, np1_out=None, nm1_out=None,
             n_cube=None, np1_cube=None, nm1_cube=None,
             rmsd_tol: float = 0.02) -> FukuiValidation:
    """Check that three ORCA jobs form a valid N-1 / N / N+1 set.

    ``*_out`` are :class:`qcr.orca_out.OrcaOutput` (or None) and ``*_cube``
    are :class:`qcr.cube.CubeFile` (or None).  Everything that is present is
    checked; nothing missing is invented.
    """
    v = FukuiValidation()
    outs = [("N", n_out), ("N+1", np1_out), ("N-1", nm1_out)]
    present = [(k, o) for k, o in outs if o is not None]

    # electron count / charge bookkeeping
    if n_out is not None:
        base_q = n_out.charge
        base_e = n_out.n_electrons
        v.details["n_electrons_N"] = base_e
        for key, o, dq, de in (("N+1", np1_out, -1, +1), ("N-1", nm1_out, +1, -1)):
            if o is None:
                continue
            if base_q is not None and o.charge is not None and o.charge != base_q + dq:
                v.blocking.append(
                    "The %s job has charge %+d; %+d is required for a system "
                    "with %d electron(s) %s the reference."
                    % (key, o.charge, base_q + dq, 1,
                       "more than" if de > 0 else "fewer than"))
            if base_e is not None and o.n_electrons is not None and \
                    o.n_electrons != base_e + de:
                v.blocking.append(
                    "The %s job has %d electrons; %d expected."
                    % (key, o.n_electrons, base_e + de))
            if o.multiplicity is not None and n_out.multiplicity is not None:
                exp = n_out.multiplicity
                # adding/removing one electron changes multiplicity by +-1
                if abs(o.multiplicity - exp) != 1:
                    v.warnings.append(
                        "The %s job has multiplicity %d against %d for N; a "
                        "difference of 1 is expected for a one-electron change."
                        % (key, o.multiplicity, exp))

    # level of theory
    lots = {k: o.level_of_theory() for k, o in present}
    if len(set(lots.values())) > 1:
        v.warnings.append(
            "Levels of theory differ between jobs: "
            + "; ".join("%s = %s" % (k, val) for k, val in lots.items())
            + ". Fukui functions from mixed methods are not meaningful.")
    v.details["levels_of_theory"] = lots

    for k, o in present:
        if o.normal_termination is False:
            v.blocking.append("The %s job did not terminate normally." % k)

    # geometry
    if n_out is not None and n_out.numbers is not None:
        for key, o in (("N+1", np1_out), ("N-1", nm1_out)):
            if o is None or o.numbers is None:
                continue
            c = check_molecules(n_out.numbers, n_out.coords,
                                o.numbers, o.coords, rmsd_tol=rmsd_tol)
            v.merge(c, prefix="%s vs N: " % key)

    # grids
    if n_cube is not None:
        for key, cb in (("N+1", np1_cube), ("N-1", nm1_cube)):
            if cb is None:
                continue
            c = check_grids(n_cube.grid, cb.grid)
            v.merge(c, prefix="%s grid vs N grid: " % key)
    return v


def compute_field(kind: str, rho_n: Grid,
                  rho_np1: Optional[Grid] = None,
                  rho_nm1: Optional[Grid] = None
                  ) -> Tuple[Grid, Dict[str, object]]:
    """Build a Fukui or dual-descriptor field on the lattice of ``rho_n``.

    All arithmetic goes through :func:`qcr.grids.combine`, which aligns the
    grids first and returns the resampling records that end up in the
    manifest.
    """
    if kind not in FUKUI_KINDS:
        raise ValueError("Unknown Fukui kind %r" % kind)

    def need(g, name):
        if g is None:
            raise GridCompatibilityError(
                "%s requires the %s density cube, which was not supplied."
                % (FUKUI_LABEL[kind], name))
        return g

    if kind == F_PLUS:
        grids, coefs, expr = [need(rho_np1, "N+1"), rho_n], [1.0, -1.0], \
            "rho(N+1) - rho(N)"
    elif kind == F_MINUS:
        grids, coefs, expr = [rho_n, need(rho_nm1, "N-1")], [1.0, -1.0], \
            "rho(N) - rho(N-1)"
    elif kind == F_ZERO:
        grids, coefs, expr = [need(rho_np1, "N+1"), need(rho_nm1, "N-1")], \
            [0.5, -0.5], "[rho(N+1) - rho(N-1)] / 2"
    else:  # dual descriptor
        grids, coefs, expr = [need(rho_np1, "N+1"), rho_n, need(rho_nm1, "N-1")], \
            [1.0, -2.0, 1.0], "rho(N+1) - 2 rho(N) + rho(N-1)"

    # Reference lattice must be rho_n so that the output is on the geometry
    # the user is looking at; reorder so rho_n leads.
    if grids[0] is not rho_n:
        order = [grids.index(rho_n)] if rho_n in grids else []
        if order:
            i = order[0]
            grids = [grids[i]] + grids[:i] + grids[i + 1:]
            coefs = [coefs[i]] + coefs[:i] + coefs[i + 1:]

    field, records = combine(grids, coefs)
    meta: Dict[str, object] = {
        "kind": kind,
        "expression": expr,
        "label": FUKUI_LABEL[kind],
        "unit": "electrons/bohr^3",
        "resampling": [r for r in records if r.get("operation") != "none"],
        "integral_electrons": float(field.integral()),
        "stats": field.stats(),
    }
    return field, meta


def condensed_from_charges(q_n: np.ndarray, q_np1: Optional[np.ndarray] = None,
                           q_nm1: Optional[np.ndarray] = None,
                           scheme: str = "hirshfeld") -> Dict[str, object]:
    """Condensed Fukui indices from atomic charges of the three species.

    Uses the charge-difference convention
    ``f+ = q(N) - q(N+1)`` and ``f- = q(N-1) - q(N)``, i.e. a *positive* value
    always means the atom accumulates electron density in that process.
    """
    q_n = np.asarray(q_n, dtype=np.float64)
    out: Dict[str, object] = {
        "scheme": scheme,
        "convention": "f+ = q(N) - q(N+1);  f- = q(N-1) - q(N);  "
                      "Delta f = f+ - f-",
        "q_n": q_n,
    }
    n = q_n.shape[0]
    if q_np1 is not None:
        q_np1 = np.asarray(q_np1, dtype=np.float64)
        if q_np1.shape[0] != n:
            raise ValueError("Charge arrays have different lengths (%d vs %d)."
                             % (n, q_np1.shape[0]))
        out["q_np1"] = q_np1
        out[F_PLUS] = q_n - q_np1
    if q_nm1 is not None:
        q_nm1 = np.asarray(q_nm1, dtype=np.float64)
        if q_nm1.shape[0] != n:
            raise ValueError("Charge arrays have different lengths (%d vs %d)."
                             % (n, q_nm1.shape[0]))
        out["q_nm1"] = q_nm1
        out[F_MINUS] = q_nm1 - q_n
    if F_PLUS in out and F_MINUS in out:
        out[F_ZERO] = 0.5 * (out[F_PLUS] + out[F_MINUS])   # type: ignore[operator]
        out[DUAL] = out[F_PLUS] - out[F_MINUS]             # type: ignore[operator]
        s = float(np.abs(out[F_PLUS]).sum())               # type: ignore[arg-type]
        out["sum_f_plus"] = float(np.sum(out[F_PLUS]))     # type: ignore[arg-type]
        out["sum_f_minus"] = float(np.sum(out[F_MINUS]))   # type: ignore[arg-type]
        out["normalisation_note"] = (
            "Exact condensed Fukui functions sum to 1. Sums here: "
            "f+ = %.4f, f- = %.4f. Deviations indicate basis-set or "
            "partitioning error." % (out["sum_f_plus"], out["sum_f_minus"]))
    return out


def rank_sites(values: np.ndarray, symbols: Sequence[str],
               top: int = 10, largest: bool = True) -> List[Dict[str, object]]:
    """Most reactive atoms according to a condensed descriptor."""
    v = np.asarray(values, dtype=np.float64)
    order = np.argsort(-v if largest else v)
    out = []
    for i in order[:top]:
        out.append({"index": int(i),
                    "label": "%s%d" % (symbols[i] if i < len(symbols) else "?",
                                       int(i) + 1),
                    "value": float(v[i])})
    return out


def dual_descriptor_regions(field: Grid, isovalue: float
                            ) -> Dict[str, object]:
    """Volumes of the electrophilic (Delta f > 0) and nucleophilic
    (Delta f < 0) regions at a given isovalue -- a compact, quotable number
    to put beside the picture."""
    d = field.data
    vv = field.voxel_volume
    return {
        "isovalue": float(isovalue),
        "volume_positive_ang3": float((d > isovalue).sum()) * vv,
        "volume_negative_ang3": float((d < -isovalue).sum()) * vv,
        "max": float(d.max()), "min": float(d.min()),
    }
