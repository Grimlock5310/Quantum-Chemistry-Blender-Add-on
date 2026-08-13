"""UV/Vis spectrum construction from TD-DFT results.

Normalisation
-------------
Both line shapes are **area-normalised to the same integrated intensity**, so
switching between Gaussian and Lorentzian changes the band shape but not the
oscillator-strength content:

    integral eps(nu) d nu  =  2.3148e8 * f      [L mol^-1 cm^-2, nu in cm^-1]

which is the inverse of the familiar ``f = 4.32e-9 * integral eps d nu``.

Broadening always happens on a **linear energy axis** (cm^-1 by default, eV
optionally).  Broadening directly in wavelength is *not* equivalent and
produces asymmetric bands; the wavelength plot is obtained by relabelling the
energy axis, which is what ``orca_mapspc`` also does.
"""

from __future__ import annotations

import math
import os
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .units import (CM1_TO_NM, EV_TO_CM1, EV_TO_NM, FWHM_TO_SIGMA,
                    SIGMA_TO_FWHM)

#: integral eps d(nu~) = OSC_TO_AREA * f   (eps in L/mol/cm, nu~ in cm^-1)
OSC_TO_AREA = 2.3148e8

AXIS_NM = "nm"
AXIS_EV = "ev"
AXIS_CM1 = "cm1"
AXES = (AXIS_NM, AXIS_EV, AXIS_CM1)

SHAPE_GAUSSIAN = "gaussian"
SHAPE_LORENTZIAN = "lorentzian"


class Transition:
    __slots__ = ("index", "energy_cm", "fosc", "label")

    def __init__(self, index: int, energy_cm: float, fosc: float,
                 label: str = ""):
        self.index = index
        self.energy_cm = float(energy_cm)
        self.fosc = float(fosc)
        self.label = label

    @property
    def energy_ev(self) -> float:
        return self.energy_cm / EV_TO_CM1

    @property
    def wavelength_nm(self) -> float:
        return CM1_TO_NM / self.energy_cm if self.energy_cm else float("inf")


class Spectrum:
    """A broadened spectrum plus the sticks it was built from."""

    def __init__(self, x: np.ndarray, y: np.ndarray, axis: str,
                 transitions: Sequence[Transition],
                 settings: Optional[Dict[str, object]] = None):
        self.x = np.asarray(x, dtype=np.float64)
        self.y = np.asarray(y, dtype=np.float64)
        self.axis = axis
        self.transitions = list(transitions)
        self.settings: Dict[str, object] = settings or {}

    @property
    def x_label(self) -> str:
        return {AXIS_NM: "Wavelength (nm)",
                AXIS_EV: "Energy (eV)",
                AXIS_CM1: "Wavenumber (cm⁻¹)"}[self.axis]

    @property
    def y_label(self) -> str:
        if self.settings.get("normalize"):
            return "Normalised absorbance"
        return "ε (L mol⁻¹ cm⁻¹)"

    def lambda_max(self) -> Optional[float]:
        if self.y.size == 0 or not np.any(self.y > 0):
            return None
        i = int(np.argmax(self.y))
        return float(self.x[i])

    def stick_positions(self) -> Tuple[np.ndarray, np.ndarray]:
        """Stick x-positions on the current axis and their peak heights."""
        if not self.transitions:
            return np.zeros(0), np.zeros(0)
        e = np.array([t.energy_cm for t in self.transitions])
        f = np.array([t.fosc for t in self.transitions])
        x = _from_cm1(e, self.axis)
        return x, f

    def as_dict(self) -> Dict[str, object]:
        return {
            "axis": self.axis, "n_points": int(self.x.size),
            "n_transitions": len(self.transitions),
            "lambda_max": self.lambda_max(),
            "settings": dict(self.settings),
        }


def _from_cm1(cm1: np.ndarray, axis: str) -> np.ndarray:
    if axis == AXIS_CM1:
        return cm1
    if axis == AXIS_EV:
        return cm1 / EV_TO_CM1
    with np.errstate(divide="ignore"):
        return CM1_TO_NM / cm1


def _to_cm1(x: np.ndarray, axis: str) -> np.ndarray:
    if axis == AXIS_CM1:
        return x
    if axis == AXIS_EV:
        return x * EV_TO_CM1
    with np.errstate(divide="ignore"):
        return CM1_TO_NM / x


def build_spectrum(transitions: Sequence[Transition],
                   axis: str = AXIS_NM,
                   shape: str = SHAPE_GAUSSIAN,
                   fwhm: float = 3000.0,
                   fwhm_unit: str = AXIS_CM1,
                   x_min: Optional[float] = None,
                   x_max: Optional[float] = None,
                   n_points: int = 2000,
                   normalize: bool = False,
                   scale_shift_ev: float = 0.0) -> Spectrum:
    """Broaden a stick spectrum.

    Parameters
    ----------
    axis
        Axis of the returned spectrum (``nm``, ``ev`` or ``cm1``).
    fwhm, fwhm_unit
        Band width, given in ``cm1`` or ``ev``.  Broadening is applied on the
        linear energy grid regardless of the display axis.
    scale_shift_ev
        Rigid shift added to every excitation energy.  Recorded in the
        settings so a shifted spectrum can never be mistaken for a raw one.
    """
    if shape not in (SHAPE_GAUSSIAN, SHAPE_LORENTZIAN):
        raise ValueError("Unknown line shape %r" % shape)
    if axis not in AXES:
        raise ValueError("Unknown axis %r" % axis)

    trans = [t for t in transitions if t.energy_cm > 0]
    if not trans:
        return Spectrum(np.zeros(0), np.zeros(0), axis, [],
                        {"shape": shape, "fwhm": fwhm, "fwhm_unit": fwhm_unit,
                         "empty": True})

    shift_cm = scale_shift_ev * EV_TO_CM1
    e_cm = np.array([t.energy_cm for t in trans]) + shift_cm
    f = np.array([t.fosc for t in trans])

    fwhm_cm = fwhm * EV_TO_CM1 if fwhm_unit == AXIS_EV else float(fwhm)
    if fwhm_cm <= 0:
        raise ValueError("Band width must be positive.")

    # Choose the evaluation window on the energy axis.
    pad = 3.0 * fwhm_cm
    if axis == AXIS_NM:
        lo_nm = x_min if x_min is not None else max(
            50.0, CM1_TO_NM / (e_cm.max() + pad))
        hi_nm = x_max if x_max is not None else min(
            2000.0, CM1_TO_NM / max(1.0, e_cm.min() - pad))
        if hi_nm <= lo_nm:
            lo_nm, hi_nm = 200.0, 800.0
        x = np.linspace(lo_nm, hi_nm, n_points)
        grid_cm = CM1_TO_NM / x
    else:
        if axis == AXIS_EV:
            lo = x_min if x_min is not None else max(
                0.05, (e_cm.min() - pad) / EV_TO_CM1)
            hi = x_max if x_max is not None else (e_cm.max() + pad) / EV_TO_CM1
        else:
            lo = x_min if x_min is not None else max(0.0, e_cm.min() - pad)
            hi = x_max if x_max is not None else e_cm.max() + pad
        if hi <= lo:
            hi = lo + 1.0
        x = np.linspace(lo, hi, n_points)
        grid_cm = _to_cm1(x, axis)

    y = np.zeros_like(grid_cm)
    if shape == SHAPE_GAUSSIAN:
        sigma = fwhm_cm * FWHM_TO_SIGMA           # standard deviation, cm^-1
        norm = 1.0 / (sigma * math.sqrt(2.0 * math.pi))
        for ec, fi in zip(e_cm, f):
            if fi == 0.0:
                continue
            d = (grid_cm - ec) / sigma
            y += OSC_TO_AREA * fi * norm * np.exp(-0.5 * d * d)
    else:
        gamma = 0.5 * fwhm_cm                      # HWHM, cm^-1
        for ec, fi in zip(e_cm, f):
            if fi == 0.0:
                continue
            y += OSC_TO_AREA * fi * (gamma / math.pi) / \
                ((grid_cm - ec) ** 2 + gamma * gamma)

    settings: Dict[str, object] = {
        "shape": shape, "fwhm": float(fwhm), "fwhm_unit": fwhm_unit,
        "fwhm_cm1": float(fwhm_cm), "n_points": int(n_points),
        "normalize": bool(normalize),
        "energy_shift_ev": float(scale_shift_ev),
        "intensity_convention":
            "integral eps d(nu~) = %.4e * f  (eps in L/mol/cm)" % OSC_TO_AREA,
        "broadened_on": "linear cm^-1 grid",
    }
    if normalize and np.any(y > 0):
        y = y / y.max()
    return Spectrum(x, y, axis, trans, settings)


def transitions_from_orca(states: Sequence[object]) -> List[Transition]:
    """Convert :class:`qcr.orca_out.ExcitedState` objects to transitions."""
    out: List[Transition] = []
    for s in states:
        cm = getattr(s, "energy_cm", None)
        f = getattr(s, "fosc", None)
        if cm is None and getattr(s, "energy_ev", None) is not None:
            cm = float(getattr(s, "energy_ev")) * EV_TO_CM1
        if cm is None or f is None:
            continue
        out.append(Transition(int(getattr(s, "index", len(out) + 1)),
                              float(cm), float(f),
                              getattr(s, "label", "") or ""))
    return out


# ---------------------------------------------------------------------------
# orca_mapspc output
# ---------------------------------------------------------------------------
def read_mapspc_dat(path: str) -> Tuple[np.ndarray, np.ndarray, Dict[str, object]]:
    """Read ``<job>.out.ABS.dat`` written by ``orca_mapspc``.

    Column 1 is the energy axis (cm^-1 by default, nm with ``-eV``/``-nm``
    switches) and column 2 the broadened intensity; further columns hold the
    per-state contributions.  Only the first two are used.
    """
    rows = []
    with open(os.fspath(path), "r", errors="replace") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            try:
                rows.append([float(p[0]), float(p[1])])
            except (ValueError, IndexError):
                continue
    if not rows:
        raise ValueError("No numeric data in mapspc file '%s'." % path)
    a = np.array(rows)
    x, y = a[:, 0], a[:, 1]
    axis = AXIS_CM1
    if x.max() < 100.0:
        axis = AXIS_EV
    elif x.max() <= 3000.0 and x.min() >= 50.0:
        axis = AXIS_NM
    return x, y, {"source": os.fspath(path), "axis": axis,
                  "n_points": int(x.size)}


def read_mapspc_stk(path: str) -> List[Transition]:
    """Read ``<job>.out.ABS.stk`` (stick list) written by ``orca_mapspc``."""
    out: List[Transition] = []
    with open(os.fspath(path), "r", errors="replace") as fh:
        for i, ln in enumerate(fh):
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            try:
                x, inten = float(p[0]), float(p[1])
            except (ValueError, IndexError):
                continue
            # mapspc writes the same unit as the .dat file it accompanies.
            cm = x * EV_TO_CM1 if x < 100.0 else (
                CM1_TO_NM / x if x < 3000.0 else x)
            out.append(Transition(i + 1, cm, inten))
    return out


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------
def to_csv(spectrum: Spectrum, path: str, include_sticks: bool = True) -> str:
    """Write the broadened curve and (optionally) the stick list."""
    from . import paths as qpaths
    path = qpaths.normalize(path)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(qpaths.extended(path), "w", newline="\n", encoding="utf-8") as fh:
        fh.write("# Quantum Chemistry Renderer -- UV/Vis spectrum\n")
        for k, v in sorted(spectrum.settings.items()):
            fh.write("# %s = %s\n" % (k, v))
        fh.write("%s,%s\n" % (spectrum.x_label, spectrum.y_label))
        for xx, yy in zip(spectrum.x, spectrum.y):
            fh.write("%.6f,%.8g\n" % (xx, yy))
    if include_sticks and spectrum.transitions:
        stem, ext = os.path.splitext(path)
        spath = stem + "_sticks" + ext
        with open(qpaths.extended(spath), "w", newline="\n", encoding="utf-8") as fh:
            fh.write("state,energy_ev,energy_cm1,wavelength_nm,fosc,label\n")
            for t in spectrum.transitions:
                fh.write("%d,%.6f,%.2f,%.3f,%.8g,%s\n"
                         % (t.index, t.energy_ev, t.energy_cm,
                            t.wavelength_nm, t.fosc, t.label))
    return path


def common_axis(spectra: Sequence[Spectrum]) -> Tuple[float, float]:
    """Shared x-range for a comparable series of compounds."""
    lo = min(float(s.x.min()) for s in spectra if s.x.size)
    hi = max(float(s.x.max()) for s in spectra if s.x.size)
    return lo, hi


def common_intensity(spectra: Sequence[Spectrum]) -> float:
    return max(float(s.y.max()) for s in spectra if s.y.size) or 1.0
