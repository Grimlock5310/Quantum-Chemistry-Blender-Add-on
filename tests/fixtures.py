"""Synthetic fixtures with analytically known values.

Every fixture here has a closed-form answer, so a test can check a *number*
rather than only that the code ran.  Real ORCA files are used separately for
integration tests, and are never modified.
"""

from __future__ import annotations

import math
import os
import tempfile
from typing import Optional, Tuple

import numpy as np

from qcr.cube import Grid
from qcr.units import BOHR_TO_ANG


def orthogonal_grid(n: int = 41, extent: float = 5.0) -> Tuple[np.ndarray, Grid]:
    """Cubic grid spanning [-extent, extent] with an empty field."""
    step = 2.0 * extent / (n - 1)
    axes = np.eye(3) * step
    origin = np.array([-extent, -extent, -extent])
    return np.linspace(-extent, extent, n), Grid(origin, axes, np.zeros((n, n, n)))


def gaussian_field(n: int = 41, extent: float = 5.0, alpha: float = 1.0,
                   center=(0.0, 0.0, 0.0)) -> Grid:
    """f(r) = exp(-alpha |r - c|^2).

    Analytic integral over all space = (pi/alpha)^(3/2).
    """
    ax, grid = orthogonal_grid(n, extent)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    c = np.asarray(center)
    r2 = (X - c[0]) ** 2 + (Y - c[1]) ** 2 + (Z - c[2]) ** 2
    return Grid(grid.origin, grid.axes, np.exp(-alpha * r2))


def sphere_field(n: int = 65, extent: float = 4.0) -> Grid:
    """f(r) = -|r|, so the region f > -R is exactly the ball of radius R."""
    ax, grid = orthogonal_grid(n, extent)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    return Grid(grid.origin, grid.axes, -np.sqrt(X ** 2 + Y ** 2 + Z ** 2))


def p_orbital_field(n: int = 49, extent: float = 5.0) -> Grid:
    """A 2p_x-like function: x * exp(-r^2/2). Antisymmetric in x."""
    ax, grid = orthogonal_grid(n, extent)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    return Grid(grid.origin, grid.axes,
                X * np.exp(-(X ** 2 + Y ** 2 + Z ** 2) / 2.0))


def linear_field(n: int = 21, extent: float = 5.0,
                 coeffs=(1.0, 2.0, -3.0), offset: float = 0.5) -> Grid:
    """f(r) = a.x + b.y + c.z + d -- interpolation must be exact for this."""
    ax, grid = orthogonal_grid(n, extent)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    a, b, c = coeffs
    return Grid(grid.origin, grid.axes, a * X + b * Y + c * Z + offset)


def skewed_grid(n: int = 41, step: float = 0.25,
                shear=(0.35, 0.15, 0.2)) -> Grid:
    """A deliberately non-orthogonal lattice with an empty field."""
    s1, s2, s3 = shear
    axes = np.array([[step, 0.0, 0.0],
                     [s1 * step, step, 0.0],
                     [s2 * step, s3 * step, step]])
    origin = np.array([-6.0, -6.0, -6.0])
    return Grid(origin, axes, np.zeros((n, n, n)))


def skewed_sphere(n: int = 65, step: float = 0.14) -> Grid:
    """``f = -|r|`` sampled on a sheared lattice, so the ball radius is exact
    even though the voxels are parallelepipeds."""
    g = skewed_grid(n, step)
    i = np.arange(n, dtype=np.float64)
    I, J, K = np.meshgrid(i, i, i, indexing="ij")
    idx = np.stack([I.ravel(), J.ravel(), K.ravel()], axis=1)
    cart = g.index_to_cart(idx)
    # centre the box on the origin
    centre = g.index_to_cart(np.array([(n - 1) / 2.0] * 3))
    cart = cart - centre
    data = (-np.linalg.norm(cart, axis=1)).reshape(n, n, n)
    return Grid(g.origin - centre, g.axes, data)


def two_charge_esp(n: int = 41, extent: float = 5.0,
                   q=(1.0, -1.0), positions=((-1.5, 0, 0), (1.5, 0, 0)),
                   softening: float = 0.4) -> Grid:
    """Softened point-charge potential: V(r) = sum q_i / sqrt(|r-r_i|^2 + s^2).

    Analytic, signed, and with a known sign at every probe point -- exactly
    what an ESP-mapping test needs.
    """
    ax, grid = orthogonal_grid(n, extent)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    v = np.zeros_like(X)
    for qi, pi in zip(q, positions):
        d2 = (X - pi[0]) ** 2 + (Y - pi[1]) ** 2 + (Z - pi[2]) ** 2
        v += qi / np.sqrt(d2 + softening ** 2)
    return Grid(grid.origin, grid.axes, v)


CUBE_TEMPLATE_HEADER = """Synthetic cube for testing
{comment2}
{natoms:5d} {ox:12.6f} {oy:12.6f} {oz:12.6f}{nval}
{n0:5d} {a00:12.6f} {a01:12.6f} {a02:12.6f}
{n1:5d} {a10:12.6f} {a11:12.6f} {a12:12.6f}
{n2:5d} {a20:12.6f} {a21:12.6f} {a22:12.6f}
"""


def write_test_cube(path: str, grid: Grid, numbers=(1,), coords=((0.0, 0.0, 0.0),),
                    in_bohr: bool = True, orbital_ids=None,
                    comment2: str = "test field") -> str:
    """Write a cube by hand (not via qcr.cube.write_cube) so the reader is
    tested against an independent writer."""
    conv = 1.0 / BOHR_TO_ANG if in_bohr else 1.0
    sign = 1 if in_bohr else -1
    o = grid.origin * conv
    ax = grid.axes * conv
    n0, n1, n2 = grid.shape
    natoms = len(numbers)
    if orbital_ids:
        natoms = -natoms
    with open(path, "w", newline="\n") as fh:
        fh.write(CUBE_TEMPLATE_HEADER.format(
            comment2=comment2, natoms=natoms, ox=o[0], oy=o[1], oz=o[2],
            nval="", n0=sign * n0, a00=ax[0, 0], a01=ax[0, 1], a02=ax[0, 2],
            n1=sign * n1, a10=ax[1, 0], a11=ax[1, 1], a12=ax[1, 2],
            n2=sign * n2, a20=ax[2, 0], a21=ax[2, 1], a22=ax[2, 2]))
        for z, c in zip(numbers, np.asarray(coords) * conv):
            fh.write("%5d %12.6f %12.6f %12.6f %12.6f\n"
                     % (z, float(z), c[0], c[1], c[2]))
        if orbital_ids:
            fh.write("%5d" % len(orbital_ids)
                     + "".join("%5d" % i for i in orbital_ids) + "\n")
        flat = grid.data.reshape(n0 * n1, n2)
        for row in flat:
            for start in range(0, n2, 6):
                fh.write("".join("%13.5E" % v for v in row[start:start + 6]))
                fh.write("\n")
    return path


MINIMAL_ORCA_OUT = """
                                 *****************
                                 * O   R   C   A *
                                 *****************

                         Program Version 6.1.1  -  RELEASE   -

================================================================================
                                       INPUT FILE
================================================================================
NAME = test.inp
|  1> ! PBE0 D3BJ def2-SVP TightSCF
|  2> * xyz 0 1
|  3> O 0.0 0.0 0.0
|  4> H 0.0 0.0 0.96
|  5> H 0.93 0.0 -0.24
|  6> *

Your calculation utilizes the basis: def2-SVP

---------------------------------
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O     0.000000    0.000000    0.000000
  H     0.000000    0.000000    0.960000
  H     0.930000    0.000000   -0.240000

 Total Charge           Charge          ....    0
 Multiplicity           Mult            ....    1
 Number of Electrons    NEL             ....   10
 Basis Dimension        Dim             ....   24

 Density Functional     Method          .... DFT(GTOs)

----------------
ORBITAL ENERGIES
----------------

  NO   OCC          E(Eh)            E(eV)
   0   2.0000     -19.214634      -522.8568
   1   2.0000      -1.000000       -27.2114
   2   2.0000      -0.500000       -13.6057
   3   2.0000      -0.400000       -10.8846
   4   2.0000      -0.300000        -8.1634
   5   0.0000       0.100000         2.7211
   6   0.0000       0.200000         5.4423

FINAL SINGLE POINT ENERGY      -76.400000000000

-----------------------
MULLIKEN ATOMIC CHARGES
-----------------------
   0 O :   -0.700000
   1 H :    0.350000
   2 H :    0.350000
Sum of atomic charges:    0.0000000

----------------------
LOEWDIN ATOMIC CHARGES
----------------------
   0 O :   -0.400000
   1 H :    0.200000
   2 H :    0.200000

------------------
HIRSHFELD ANALYSIS
------------------

Total integrated alpha density =      5.000000000
Total integrated beta density  =      5.000000000

  ATOM     CHARGE      SPIN
   0 O   -0.300000    0.000000
   1 H    0.150000    0.000000
   2 H    0.150000    0.000000

                      *****************************
                      * MAYER POPULATION ANALYSIS *
                      *****************************

  ATOM       NA         ZA         QA         VA         BVA        FA
  0 O      8.7000     8.0000    -0.7000     1.9000     1.9000     0.0000
  1 H      0.6500     1.0000     0.3500     0.9500     0.9500     0.0000
  2 H      0.6500     1.0000     0.3500     0.9500     0.9500     0.0000

  Mayer bond orders larger than 0.100000
B(  0-O ,  1-H ) :   0.9500 B(  0-O ,  2-H ) :   0.9500

------------------------------------------------------------------------------
                              ORCA TERMINATED NORMALLY
------------------------------------------------------------------------------
TOTAL RUN TIME: 0 days 0 hours 0 minutes 1 seconds 0 msec
"""

MINIMAL_TDDFT_TAIL = """
------------------------------------
TD-DFT/TDA EXCITED STATES (SINGLETS)
------------------------------------

the weight of the individual excitations are printed if larger than 1.0e-02

STATE  1:  E=   0.100000 au      2.721 eV    21947.5 cm**-1 <S**2> =   0.000000 Mult 1
    4a ->   5a  :     0.900000 (c=  0.94868330)

STATE  2:  E=   0.150000 au      4.082 eV    32921.2 cm**-1 <S**2> =   0.000000 Mult 1
    3a ->   5a  :     0.800000 (c=  0.89442719)

-----------------------------------------------------------------------------
         ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS
-----------------------------------------------------------------------------
     Transition      Energy     Energy  Wavelength fosc(D2)      D2        DX        DY        DZ
                      (eV)      (cm-1)    (nm)                 (au**2)    (au)      (au)      (au)
-----------------------------------------------------------------------------
  0-1A  ->  1-1A    2.721000   21947.5   455.6   0.010000000   0.10000   0.30000   0.00000   0.00000
  0-1A  ->  2-1A    4.082000   32921.2   303.7   0.040000000   0.30000   0.50000   0.00000   0.00000

"""

MINIMAL_CPPROP = """ ----------------   CP     1,      Type (3,-3)   ----------------
 Corresponding nucleus:     1(O )
 Position (Bohr):        0.000000000000    0.000000000000    0.000000000000
 Position (Angstrom):    0.000000000000    0.000000000000    0.000000000000
 Density of all electrons:  0.2900000000E+03
 Laplacian of electron density: -0.1000000000E+05
 Energy density E(r) or H(r): -0.1000000000E+03
 Ellipticity of electron density:    0.000000

 ----------------   CP     2,      Type (3,-1)   ----------------
 Position (Bohr):        0.000000000000    0.000000000000    0.907000000000
 Position (Angstrom):    0.000000000000    0.000000000000    0.480000000000
 Density of all electrons:  0.3700000000E+00
 Laplacian of electron density: -0.2500000000E+01
 Energy density E(r) or H(r): -0.7000000000E+00
 Ellipticity of electron density:    0.012000

 ----------------   CP     3,      Type (3,-1)   ----------------
 Position (Bohr):        0.878000000000    0.000000000000   -0.227000000000
 Position (Angstrom):    0.465000000000    0.000000000000   -0.120000000000
 Density of all electrons:  0.3600000000E+00
 Laplacian of electron density: -0.2400000000E+01
 Energy density E(r) or H(r): -0.6800000000E+00
 Ellipticity of electron density:    0.014000
"""

MINIMAL_CDFT = """ Note: header line

 Hirshfeld charges, condensed Fukui functions and condensed dual descriptors
 Units used below are "e" (elementary charge)
     Atom     q(N)    q(N+1)   q(N-1)     f-       f+       f0      CDD
     1(O )  -0.3000  -0.5000  -0.1000   0.2000   0.2000   0.2000   0.0000
     2(H )   0.1500   0.0500   0.3000   0.1500   0.1000   0.1250  -0.0500
     3(H )   0.1500  -0.5500   0.8000   0.6500   0.7000   0.6750   0.0500

 Condensed local softness (e/Hartree), relative electrophilicity/nucleophilicity
     Atom         s-          s+          s0        s+/s-       s-/s+       s(2)
     1(O )      0.4000      0.4000      0.4000      1.0000      1.0000      0.0000
     2(H )      0.3000      0.2000      0.2500      0.6667      1.5000     -0.1000
     3(H )      1.3000      1.4000      1.3500      1.0769      0.9286      0.1000

 E(N):      -76.400000 Hartree
 Hardness (=fundamental gap):    0.200000 Hartree,    5.4423 eV
"""


class TempProject:
    """Builds a throw-away ORCA-like folder for discovery tests."""

    def __init__(self, name: str = "TESTMOL"):
        self.dir = tempfile.mkdtemp(prefix="qcr_test_")
        self.name = name

    def write(self, filename: str, content: str) -> str:
        path = os.path.join(self.dir, filename)
        with open(path, "w", newline="\n") as fh:
            fh.write(content)
        return path

    def write_bytes(self, filename: str, data: bytes) -> str:
        path = os.path.join(self.dir, filename)
        with open(path, "wb") as fh:
            fh.write(data)
        return path

    def standard(self) -> "TempProject":
        """N, N+1 and N-1 outputs plus a TD-DFT job."""
        self.write("%s_sp.out" % self.name, MINIMAL_ORCA_OUT)
        self.write_bytes("%s_sp.gbw" % self.name, b"\x00" * 64)
        anion = (MINIMAL_ORCA_OUT
                 .replace("Charge          ....    0", "Charge          ....   -1")
                 .replace("NEL             ....   10", "NEL             ....   11")
                 .replace("Mult            ....    1", "Mult            ....    2"))
        self.write("%s_np1.out" % self.name, anion)
        cation = (MINIMAL_ORCA_OUT
                  .replace("Charge          ....    0", "Charge          ....    1")
                  .replace("NEL             ....   10", "NEL             ....    9")
                  .replace("Mult            ....    1", "Mult            ....    2"))
        self.write("%s_nm1.out" % self.name, cation)
        self.write("%s_tddft.out" % self.name,
                   MINIMAL_ORCA_OUT + MINIMAL_TDDFT_TAIL)
        self.write("CPprop.txt", MINIMAL_CPPROP)
        self.write("CDFT.txt", MINIMAL_CDFT)
        self.write("notes.log", "this is a wrapper log, not ORCA output\n")
        self.write("summary.csv", "a,b\n1,2\n")
        return self

    def cleanup(self) -> None:
        import shutil
        shutil.rmtree(self.dir, ignore_errors=True)
