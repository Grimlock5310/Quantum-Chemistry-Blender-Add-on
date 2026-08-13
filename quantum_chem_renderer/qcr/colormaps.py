"""Colour maps and sign conventions.

Every map here is defined by explicit anchor colours so a figure can be
reproduced exactly from the manifest.  Diverging maps are stated with their
chemical meaning attached, because "red is negative" is a *convention*, not a
fact, and figures that leave it implicit are unreadable.

Accessibility
-------------
The defaults avoid distinguishing information by red/green alone.  ``bwr_esp``
(blue/white/red) is the community standard for MEP and is retained as the
default for ESP because readers expect it, but ``coolwarm_cb`` (blue/white/
orange) is offered everywhere and is the default for Fukui, NCI and charges.
"""

from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

import numpy as np

RGB = Tuple[float, float, float]


class ColorMap:
    def __init__(self, name: str, stops: Sequence[Tuple[float, RGB]],
                 diverging: bool = False, description: str = "",
                 colorblind_safe: bool = False):
        self.name = name
        self.stops = [(float(p), tuple(float(c) for c in col))
                      for p, col in stops]
        self.stops.sort(key=lambda s: s[0])
        self.diverging = diverging
        self.description = description
        self.colorblind_safe = colorblind_safe

    def __call__(self, t) -> np.ndarray:
        """Map ``t`` in [0, 1] to RGB.  Accepts scalars or arrays."""
        t = np.clip(np.asarray(t, dtype=np.float64), 0.0, 1.0)
        pos = np.array([s[0] for s in self.stops])
        cols = np.array([s[1] for s in self.stops])
        out = np.empty(t.shape + (3,), dtype=np.float64)
        for ch in range(3):
            out[..., ch] = np.interp(t, pos, cols[:, ch])
        return out

    def sample(self, n: int = 256) -> np.ndarray:
        return self(np.linspace(0.0, 1.0, n))

    def as_dict(self) -> Dict[str, object]:
        return {"name": self.name, "diverging": self.diverging,
                "colorblind_safe": self.colorblind_safe,
                "stops": [[p, list(c)] for p, c in self.stops]}


def _h(code: str) -> RGB:
    return (int(code[0:2], 16) / 255.0, int(code[2:4], 16) / 255.0,
            int(code[4:6], 16) / 255.0)


MAPS: Dict[str, ColorMap] = {}


def register(cm: ColorMap) -> ColorMap:
    MAPS[cm.name] = cm
    return cm


# -- diverging --------------------------------------------------------------
register(ColorMap("bwr_esp", [
    (0.0, _h("0000FF")), (0.25, _h("4D8CFF")), (0.5, _h("FFFFFF")),
    (0.75, _h("FF7A7A")), (1.0, _h("FF0000"))],
    diverging=True,
    description="Blue (negative potential, electron rich) -> white -> "
                "red (positive potential, electron poor). ORCA/GaussView "
                "convention."))

register(ColorMap("coolwarm_cb", [
    (0.0, _h("2166AC")), (0.25, _h("67A9CF")), (0.5, _h("F7F7F7")),
    (0.75, _h("EF8A62")), (1.0, _h("B2182B"))],
    diverging=True, colorblind_safe=True,
    description="Blue -> white -> orange/red. Colourblind-safe diverging "
                "(ColorBrewer RdBu, reversed)."))

register(ColorMap("purple_green", [
    (0.0, _h("762A83")), (0.25, _h("AF8DC3")), (0.5, _h("F7F7F7")),
    (0.75, _h("7FBF7B")), (1.0, _h("1B7837"))],
    diverging=True, colorblind_safe=True,
    description="Purple -> white -> green. Distinguishable under all common "
                "colour-vision deficiencies."))

register(ColorMap("bkr", [
    (0.0, _h("2B6BFF")), (0.5, _h("101010")), (1.0, _h("FF3B30"))],
    diverging=True,
    description="Blue -> black -> red. For dark backgrounds."))

# -- sequential -------------------------------------------------------------
register(ColorMap("viridis", [
    (0.0, _h("440154")), (0.25, _h("3B528B")), (0.5, _h("21918C")),
    (0.75, _h("5EC962")), (1.0, _h("FDE725"))],
    colorblind_safe=True,
    description="Perceptually uniform sequential map."))

register(ColorMap("inferno", [
    (0.0, _h("000004")), (0.25, _h("57106E")), (0.5, _h("BC3754")),
    (0.75, _h("F98C0A")), (1.0, _h("FCFFA4"))],
    colorblind_safe=True, description="Perceptually uniform, dark to bright."))

register(ColorMap("grey", [(0.0, (0.05, 0.05, 0.05)), (1.0, (0.95, 0.95, 0.95))],
                  colorblind_safe=True, description="Neutral greyscale."))

# -- NCI --------------------------------------------------------------------
register(ColorMap("nci_bgr", [
    (0.0, _h("0000FF")), (0.35, _h("00C8FF")), (0.5, _h("00FF00")),
    (0.65, _h("FFC800")), (1.0, _h("FF0000"))],
    diverging=True,
    description="NCIPLOT standard: blue = strong attractive (H-bond), "
                "green = weak vdW, red = strong repulsive (steric clash). "
                "Not colourblind-safe; kept because it is the field standard."))

register(ColorMap("nci_cb", [
    (0.0, _h("0571B0")), (0.35, _h("92C5DE")), (0.5, _h("F7F7F7")),
    (0.65, _h("F4A582")), (1.0, _h("CA0020"))],
    diverging=True, colorblind_safe=True,
    description="Colourblind-safe NCI palette: blue = attractive, "
                "pale = weak vdW, red = repulsive."))

DIVERGING = [k for k, v in MAPS.items() if v.diverging]
SEQUENTIAL = [k for k, v in MAPS.items() if not v.diverging]


def get(name: str) -> ColorMap:
    return MAPS.get(name, MAPS["coolwarm_cb"])


def normalize_values(values: np.ndarray, vmin: float, vmax: float,
                     symmetric: bool = False) -> np.ndarray:
    """Map physical values to [0, 1] for colour lookup."""
    v = np.asarray(values, dtype=np.float64)
    if symmetric:
        m = max(abs(vmin), abs(vmax))
        if m <= 0:
            m = 1.0
        vmin, vmax = -m, m
    span = vmax - vmin
    if abs(span) < 1e-30:
        return np.full(v.shape, 0.5)
    return np.clip((v - vmin) / span, 0.0, 1.0)


def map_values(values: np.ndarray, vmin: float, vmax: float, cmap: str,
               symmetric: bool = False) -> np.ndarray:
    return get(cmap)(normalize_values(values, vmin, vmax, symmetric))


# ---------------------------------------------------------------------------
# Sign conventions -- stated once, reused by legends and manifests
# ---------------------------------------------------------------------------
#: ``negative``/``positive`` are the full explanations used in documentation
#: and manifests; ``negative_short``/``positive_short`` are what fits beside a
#: colour bar in a figure.  Both are always present so a legend never has to
#: truncate mid-word.
SIGN_CONVENTIONS: Dict[str, Dict[str, str]] = {
    "esp": {
        "quantity": "Electrostatic potential V(r) mapped on an electron-density isosurface",
        "unit": "hartree/e (a.u.); optionally eV or kcal/(mol e)",
        "negative": "Electron-rich, attractive to an electrophile / a proton",
        "positive": "Electron-poor, attractive to a nucleophile",
        "negative_short": "electron-rich",
        "positive_short": "electron-poor",
        "default_map": "bwr_esp",
    },
    "orbital": {
        "quantity": "Molecular orbital amplitude psi(r)",
        "unit": "bohr^(-3/2)",
        "negative": "Negative phase lobe",
        "positive": "Positive phase lobe",
        "positive_short": "positive lobe",
        "negative_short": "negative lobe",
        "note": "The overall sign of an MO is arbitrary; only the relative "
                "phase between lobes is physical.",
    },
    "fukui_plus": {
        "quantity": "f+(r) = rho_(N+1)(r) - rho_N(r)",
        "unit": "electrons/bohr^3",
        "positive_short": "nucleophilic attack",
        "negative_short": "minor loss",
        "positive": "Accumulates density on reduction -> site of nucleophilic attack",
        "negative": "Loses density on reduction (usually small; sign artefacts possible)",
        "default_map": "coolwarm_cb",
    },
    "fukui_minus": {
        "quantity": "f-(r) = rho_N(r) - rho_(N-1)(r)",
        "unit": "electrons/bohr^3",
        "positive_short": "electrophilic attack",
        "negative_short": "minor gain",
        "positive": "Loses density on oxidation -> site of electrophilic attack",
        "negative": "Gains density on oxidation (usually small)",
        "default_map": "coolwarm_cb",
    },
    "dual_descriptor": {
        "quantity": "Delta f(r) = f+(r) - f-(r)",
        "unit": "electrons/bohr^3",
        "positive_short": "electrophilic site",
        "negative_short": "nucleophilic site",
        "positive": "Electrophilic region -> favours nucleophilic attack",
        "negative": "Nucleophilic region -> favours electrophilic attack",
        "default_map": "coolwarm_cb",
    },
    "spin_density": {
        "quantity": "rho_alpha(r) - rho_beta(r)",
        "unit": "electrons/bohr^3",
        "positive_short": "excess alpha",
        "negative_short": "excess beta",
        "positive": "Excess alpha spin",
        "negative": "Excess beta spin",
        "default_map": "coolwarm_cb",
    },
    "nci": {
        "quantity": "Reduced density gradient isosurface coloured by sign(lambda2)*rho",
        "unit": "electrons/bohr^3",
        "positive_short": "attractive",
        "negative_short": "repulsive",
        "negative": "Attractive interaction (hydrogen bond, strong contact)",
        "positive": "Repulsive interaction (steric clash inside a ring/cage)",
        "note": "Values near zero are weak dispersion / van der Waals contacts.",
        "default_map": "nci_cb",
    },
    "charge": {
        "quantity": "Partial atomic charge",
        "unit": "e",
        "positive_short": "electron-poor",
        "negative_short": "electron-rich",
        "negative": "Excess electron density on the atom",
        "positive": "Depleted electron density on the atom",
        "default_map": "coolwarm_cb",
        "note": "Charges from different partition schemes are not comparable; "
                "the scheme is always named in the legend.",
    },
    "difference_density": {
        "quantity": "rho_excited(r) - rho_ground(r)",
        "unit": "electrons/bohr^3",
        "positive_short": "density gained",
        "negative_short": "density lost",
        "positive": "Density gained on excitation (electron/attachment region)",
        "negative": "Density lost on excitation (hole/detachment region)",
        "default_map": "coolwarm_cb",
    },
}


def convention(kind: str) -> Dict[str, str]:
    return SIGN_CONVENTIONS.get(kind, {})


def legend_text(kind: str, vmin: float, vmax: float, unit: str = "") -> str:
    c = convention(kind)
    u = unit or c.get("unit", "")
    neg = c.get("negative", "negative")
    pos = c.get("positive", "positive")
    return "%.3g (%s)   ...   %.3g (%s)%s" % (
        vmin, neg, vmax, pos, ("  [%s]" % u) if u else "")


# -- default surface phase colours ------------------------------------------
#: Phase-lobe colour pairs.  The overall sign of an MO is arbitrary, so these
#: only ever mean "opposite phases"; the legend states which lobe is which.
PHASE_COLORS = {
    "classic": {"positive": _h("E03030"), "negative": _h("3050E0")},
    "orange_green": {"positive": _h("E8820C"), "negative": _h("36A93F")},
    "green_orange": {"positive": _h("36A93F"), "negative": _h("E8820C")},
    "blue_orange": {"positive": _h("E08214"), "negative": _h("2166AC")},
    "purple_green": {"positive": _h("1B7837"), "negative": _h("762A83")},
    "teal_magenta": {"positive": _h("D81B60"), "negative": _h("1E88E5")},
}

PHASE_DESCRIPTIONS = {
    "classic": "Red / blue. The most common orbital convention.",
    "orange_green": "Orange / green. The Chemcraft and GaussView default, and "
                    "what most published orbital figures use.",
    "green_orange": "Green / orange -- the same pair with the phases swapped.",
    "blue_orange": "Blue / orange. Colourblind-safe.",
    "purple_green": "Purple / green. Colourblind-safe.",
    "teal_magenta": "Blue / magenta. Colourblind-safe.",
}

#: Pairs that stay distinguishable under the common colour-vision
#: deficiencies.  Red/green and orange/green do not.
PHASE_COLORBLIND_SAFE = frozenset({"blue_orange", "purple_green",
                                   "teal_magenta"})
