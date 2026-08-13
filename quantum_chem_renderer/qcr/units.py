"""Physical constants and unit conversions.

All values are CODATA 2018.  The add-on works internally in **angstrom** for
geometry and in **atomic units** for scalar fields, converting only at the
boundaries (file readers, UI display, legends).
"""

from __future__ import annotations

# Length -------------------------------------------------------------------
BOHR_TO_ANG = 0.529177210903
ANG_TO_BOHR = 1.0 / BOHR_TO_ANG

# Energy -------------------------------------------------------------------
HARTREE_TO_EV = 27.211386245988
EV_TO_HARTREE = 1.0 / HARTREE_TO_EV
HARTREE_TO_KCAL = 627.5094740631
HARTREE_TO_CM1 = 219474.6313632
EV_TO_CM1 = HARTREE_TO_CM1 / HARTREE_TO_EV
EV_TO_NM = 1239.841984332  # lambda[nm] = EV_TO_NM / E[eV]
CM1_TO_NM = 1.0e7  # lambda[nm] = 1e7 / nu[cm^-1]

# Electrostatic potential --------------------------------------------------
# 1 hartree/e  ==  27.211386 V  ==  627.509 kcal/(mol*e)
AU_ESP_TO_EV = HARTREE_TO_EV
AU_ESP_TO_KCAL = HARTREE_TO_KCAL

# Spectroscopy -------------------------------------------------------------
# Peak molar absorptivity of a Gaussian band of unit oscillator strength.
# eps_max = 2.174e8 * f / sigma_cm1   (L mol^-1 cm^-1), sigma = std dev in cm^-1
GAUSS_EPS_PREFACTOR = 2.174e8
# Lorentzian: eps_max = 1.3062974e8 * f / gamma_cm1 with gamma = HWHM
LORENTZ_EPS_PREFACTOR = 1.3062974e8

FWHM_TO_SIGMA = 1.0 / 2.35482004503094938  # 1 / (2 sqrt(2 ln2))
SIGMA_TO_FWHM = 2.35482004503094938


def ev_to_nm(ev):
    """Photon energy (eV) -> wavelength (nm).  Vectorised for numpy input."""
    return EV_TO_NM / ev


def nm_to_ev(nm):
    """Wavelength (nm) -> photon energy (eV)."""
    return EV_TO_NM / nm


def cm1_to_nm(cm1):
    return CM1_TO_NM / cm1


def nm_to_cm1(nm):
    return CM1_TO_NM / nm


def ev_to_cm1(ev):
    return ev * EV_TO_CM1


def cm1_to_ev(cm1):
    return cm1 / EV_TO_CM1
