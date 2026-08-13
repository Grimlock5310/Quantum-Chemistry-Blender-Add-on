"""Element reference data.

Sources
-------
Covalent radii : Cordero et al., *Dalton Trans.* **2008**, 2832.  For the
    transition metals with high/low spin entries the average is used, which is
    the value most codes adopt for bond perception.
van der Waals  : Alvarez, *Dalton Trans.* **2013**, 42, 8617 (a consistent set
    covering the whole periodic table), falling back to Bondi for H/C/N/O/F.
Colours        : Jmol/CPK palette -- the de-facto standard in chemistry
    publications, so figures made here match what referees expect.

Nothing in this module depends on ``bpy``.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

# Z  Sym  covalent(A)  vdW(A)  mass(u)  hexcolour
_TABLE = """
1   H   0.31 1.20   1.008  FFFFFF
2   He  0.28 1.43   4.003  D9FFFF
3   Li  1.28 2.12   6.941  CC80FF
4   Be  0.96 1.98   9.012  C2FF00
5   B   0.84 1.91  10.811  FFB5B5
6   C   0.76 1.77  12.011  909090
7   N   0.71 1.66  14.007  3050F8
8   O   0.66 1.50  15.999  FF0D0D
9   F   0.57 1.46  18.998  90E050
10  Ne  0.58 1.58  20.180  B3E3F5
11  Na  1.66 2.50  22.990  AB5CF2
12  Mg  1.41 2.51  24.305  8AFF00
13  Al  1.21 2.25  26.982  BFA6A6
14  Si  1.11 2.19  28.086  F0C8A0
15  P   1.07 1.90  30.974  FF8000
16  S   1.05 1.89  32.065  FFFF30
17  Cl  1.02 1.82  35.453  1FF01F
18  Ar  1.06 1.83  39.948  80D1E3
19  K   2.03 2.73  39.098  8F40D4
20  Ca  1.76 2.62  40.078  3DFF00
21  Sc  1.70 2.58  44.956  E6E6E6
22  Ti  1.60 2.46  47.867  BFC2C7
23  V   1.53 2.42  50.942  A6A6AB
24  Cr  1.39 2.45  51.996  8A99C7
25  Mn  1.50 2.45  54.938  9C7AC7
26  Fe  1.42 2.44  55.845  E06633
27  Co  1.38 2.40  58.933  F090A0
28  Ni  1.24 2.40  58.693  50D050
29  Cu  1.32 2.38  63.546  C88033
30  Zn  1.22 2.39  65.380  7D80B0
31  Ga  1.22 2.32  69.723  C28F8F
32  Ge  1.20 2.29  72.640  668F8F
33  As  1.19 1.88  74.922  BD80E3
34  Se  1.20 1.82  78.960  FFA100
35  Br  1.20 1.86  79.904  A62929
36  Kr  1.16 2.25  83.798  5CB8D1
37  Rb  2.20 3.21  85.468  702EB0
38  Sr  1.95 2.84  87.620  00FF00
39  Y   1.90 2.75  88.906  94FFFF
40  Zr  1.75 2.52  91.224  94E0E0
41  Nb  1.64 2.56  92.906  73C2C9
42  Mo  1.54 2.45  95.960  54B5B5
43  Tc  1.47 2.44  98.000  3B9E9E
44  Ru  1.46 2.46 101.070  248F8F
45  Rh  1.42 2.44 102.906  0A7D8C
46  Pd  1.39 2.15 106.420  006985
47  Ag  1.45 2.53 107.868  C0C0C0
48  Cd  1.44 2.49 112.411  FFD98F
49  In  1.42 2.43 114.818  A67573
50  Sn  1.39 2.42 118.710  668080
51  Sb  1.39 2.47 121.760  9E63B5
52  Te  1.38 1.99 127.600  D47A00
53  I   1.39 2.04 126.904  940094
54  Xe  1.40 2.06 131.293  429EB0
55  Cs  2.44 3.48 132.905  57178F
56  Ba  2.15 3.03 137.327  00C900
57  La  2.07 2.98 138.905  70D4FF
58  Ce  2.04 2.88 140.116  FFFFC7
59  Pr  2.03 2.92 140.908  D9FFC7
60  Nd  2.01 2.95 144.242  C7FFC7
61  Pm  1.99 2.90 145.000  A3FFC7
62  Sm  1.98 2.90 150.360  8FFFC7
63  Eu  1.98 2.87 151.964  61FFC7
64  Gd  1.96 2.83 157.250  45FFC7
65  Tb  1.94 2.79 158.925  30FFC7
66  Dy  1.92 2.87 162.500  1FFFC7
67  Ho  1.92 2.81 164.930  00FF9C
68  Er  1.89 2.83 167.259  00E675
69  Tm  1.90 2.79 168.934  00D452
70  Yb  1.87 2.80 173.054  00BF38
71  Lu  1.87 2.74 174.967  00AB24
72  Hf  1.75 2.63 178.490  4DC2FF
73  Ta  1.70 2.53 180.948  4DA6FF
74  W   1.62 2.57 183.840  2194D6
75  Re  1.51 2.49 186.207  267DAB
76  Os  1.44 2.48 190.230  266696
77  Ir  1.41 2.41 192.217  175487
78  Pt  1.36 2.29 195.084  D0D0E0
79  Au  1.36 2.32 196.967  FFD123
80  Hg  1.32 2.45 200.590  B8B8D0
81  Tl  1.45 2.47 204.383  A6544D
82  Pb  1.46 2.60 207.200  575961
83  Bi  1.48 2.54 208.980  9E4FB5
84  Po  1.40 2.93 209.000  AB5C00
85  At  1.50 2.88 210.000  754F45
86  Rn  1.50 2.71 222.000  428296
87  Fr  2.60 3.02 223.000  420066
88  Ra  2.21 2.81 226.000  007D00
89  Ac  2.15 2.83 227.000  70ABFA
90  Th  2.06 2.79 232.038  00BAFF
91  Pa  2.00 2.43 231.036  00A1FF
92  U   1.96 2.17 238.029  008FFF
93  Np  1.90 2.21 237.000  0080FF
94  Pu  1.87 2.43 244.000  006BFF
95  Am  1.80 2.44 243.000  545CF2
96  Cm  1.69 2.45 247.000  785CE3
97  Bk  1.68 2.44 247.000  8A4FE3
98  Cf  1.68 2.45 251.000  A136D4
99  Es  1.65 2.45 252.000  B31FD4
100 Fm  1.67 2.45 257.000  B31FBA
101 Md  1.73 2.46 258.000  B30DA6
102 No  1.76 2.46 259.000  BD0D87
103 Lr  1.61 2.46 262.000  C70066
"""


class Element:
    """Immutable per-element record."""

    __slots__ = ("z", "symbol", "covalent", "vdw", "mass", "color")

    def __init__(self, z: int, symbol: str, covalent: float, vdw: float,
                 mass: float, color: Tuple[float, float, float]):
        self.z = z
        self.symbol = symbol
        self.covalent = covalent
        self.vdw = vdw
        self.mass = mass
        self.color = color

    def __repr__(self) -> str:  # pragma: no cover - debug helper
        return "<Element {} Z={}>".format(self.symbol, self.z)


def _hex_to_rgb(h: str) -> Tuple[float, float, float]:
    return (int(h[0:2], 16) / 255.0,
            int(h[2:4], 16) / 255.0,
            int(h[4:6], 16) / 255.0)


ELEMENTS: List[Element] = []
BY_Z: Dict[int, Element] = {}
BY_SYMBOL: Dict[str, Element] = {}

for _line in _TABLE.strip().splitlines():
    _p = _line.split()
    _el = Element(int(_p[0]), _p[1], float(_p[2]), float(_p[3]),
                  float(_p[4]), _hex_to_rgb(_p[5]))
    ELEMENTS.append(_el)
    BY_Z[_el.z] = _el
    BY_SYMBOL[_el.symbol.upper()] = _el

_DUMMY = Element(0, "X", 0.70, 1.70, 0.0, (0.85, 0.30, 0.85))

# Element groupings used by the bond-perception and styling code -------------
TRANSITION_METALS = frozenset(
    list(range(21, 31)) + list(range(39, 49)) + list(range(57, 81))
    + list(range(89, 104))
)
ALKALI = frozenset((3, 11, 19, 37, 55, 87))
ALKALINE_EARTH = frozenset((4, 12, 20, 38, 56, 88))
METALS = TRANSITION_METALS | ALKALI | ALKALINE_EARTH | frozenset(
    (13, 31, 49, 50, 81, 82, 83, 84)
)
HALOGENS = frozenset((9, 17, 35, 53, 85))
CHALCOGENS = frozenset((8, 16, 34, 52, 84))
PNICTOGENS = frozenset((7, 15, 33, 51, 83))
#: Atoms that plausibly donate a lone pair to a metal centre.
DONOR_ATOMS = frozenset((7, 8, 15, 16, 17, 34, 35, 53, 9, 6))


# ---------------------------------------------------------------------------
# Colour palettes
# ---------------------------------------------------------------------------
#: Per-element overrides on top of the Jmol/CPK base palette.  Only the
#: elements that actually differ are listed, so anything not mentioned keeps
#: its familiar Jmol colour.
PALETTES: Dict[str, Dict[int, Tuple[float, float, float]]] = {
    # The default: Jmol/CPK exactly as tabulated above.
    "jmol": {},

    # Black carbon, saturated heteroatoms, warm metals.  This is the look of
    # Chemcraft/GaussView figures, which is what most published orbital plots
    # use -- notably carbon is near-black rather than Jmol's mid grey.
    "chemcraft": {
        1: _hex_to_rgb("FFFFFF"),   # H  white
        6: _hex_to_rgb("1A1A1A"),   # C  near-black
        7: _hex_to_rgb("2040D0"),   # N  blue
        8: _hex_to_rgb("E00000"),   # O  red
        9: _hex_to_rgb("4CD137"),   # F  green
        15: _hex_to_rgb("FF8000"),  # P  orange
        16: _hex_to_rgb("F2E230"),  # S  yellow
        17: _hex_to_rgb("2ECC40"),  # Cl green
        35: _hex_to_rgb("A52A2A"),  # Br dark red
        53: _hex_to_rgb("8B008B"),  # I  purple
        24: _hex_to_rgb("8FA0C8"),  # Cr
        25: _hex_to_rgb("A05CC8"),  # Mn
        26: _hex_to_rgb("D2691E"),  # Fe
        27: _hex_to_rgb("C87A28"),  # Co warm orange-brown
        28: _hex_to_rgb("4CAF50"),  # Ni
        29: _hex_to_rgb("C87533"),  # Cu
        30: _hex_to_rgb("7D80B0"),  # Zn
        44: _hex_to_rgb("248F8F"),  # Ru
        45: _hex_to_rgb("0A7D8C"),  # Rh
        46: _hex_to_rgb("2E8B9E"),  # Pd
        78: _hex_to_rgb("B0B0C8"),  # Pt
        79: _hex_to_rgb("FFC125"),  # Au
    },

    # Higher-contrast variant for dark backgrounds and projected slides.
    "dark_background": {
        1: _hex_to_rgb("E8E8E8"),
        6: _hex_to_rgb("B4B4B4"),
        7: _hex_to_rgb("6A8CFF"),
        8: _hex_to_rgb("FF5A5A"),
        16: _hex_to_rgb("FFE94D"),
    },
}

PALETTE_DESCRIPTIONS = {
    "jmol": "Jmol/CPK. Mid-grey carbon; the web and PyMOL default.",
    "chemcraft": "Black carbon, saturated heteroatoms, warm metals. Matches "
                 "typical Chemcraft/GaussView published figures.",
    "dark_background": "Lightened for dark backgrounds and slides.",
}


def palette_color(z: int, palette: str = "jmol") -> Tuple[float, float, float]:
    """Element colour in the named palette, falling back to Jmol."""
    overrides = PALETTES.get(palette)
    if overrides:
        c = overrides.get(int(z))
        if c is not None:
            return c
    return color(z)


def get(symbol_or_z) -> Element:
    """Look up an element by symbol (case/format insensitive) or by Z.

    Unknown labels return a neutral dummy element rather than raising, because
    calculation files legitimately contain ghost atoms, point charges and
    ``Bq``/``X`` placeholders that must not abort a whole import.
    """
    if isinstance(symbol_or_z, (int,)) or (
        hasattr(symbol_or_z, "__index__") and not isinstance(symbol_or_z, str)
    ):
        return BY_Z.get(int(symbol_or_z), _DUMMY)
    s = str(symbol_or_z).strip()
    if not s:
        return _DUMMY
    # Strip trailing digits / labels such as "C12", "Fe_1", "H(1)".
    core = ""
    for ch in s:
        if ch.isalpha():
            core += ch
        else:
            break
    if not core:
        return _DUMMY
    el = BY_SYMBOL.get(core.upper())
    if el is not None:
        return el
    # Two-letter guess failed; try the first letter only ("Cx" -> "C").
    el = BY_SYMBOL.get(core[0].upper())
    return el if el is not None else _DUMMY


def symbol(z: int) -> str:
    return BY_Z[z].symbol if z in BY_Z else "X"


def atomic_number(sym: str) -> int:
    return get(sym).z


def covalent_radius(z: int) -> float:
    return BY_Z.get(z, _DUMMY).covalent


def vdw_radius(z: int) -> float:
    return BY_Z.get(z, _DUMMY).vdw


def color(z: int) -> Tuple[float, float, float]:
    return BY_Z.get(z, _DUMMY).color


def is_metal(z: int) -> bool:
    return z in METALS


def is_transition_metal(z: int) -> bool:
    return z in TRANSITION_METALS


def parse_element_field(field: str) -> Optional[int]:
    """Parse a column that may hold either a symbol or an atomic number."""
    field = field.strip()
    if not field:
        return None
    try:
        return int(float(field))
    except ValueError:
        el = get(field)
        return el.z if el.z else None
