"""Parsers for Multiwfn text output.

Covered
-------
``CPprop.txt``   QTAIM critical points and their real-space function values
``CDFT.txt``     condensed Fukui functions and dual descriptors
``paths.txt`` / ``paths.pdb``  traced bond paths, when the user exported them
``*.txt`` scatter exports for NCI (RDG vs sign(lambda2)rho)

The add-on **orchestrates** Multiwfn; it does not reimplement topology
analysis.  Critical points, their Hessian eigenvalues and the gradient paths
all come from Multiwfn (or AIMAll-compatible output).  What happens here is
parsing, sanity checking and rendering.
"""

from __future__ import annotations

import os
import re
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import elements
from .units import BOHR_TO_ANG

CP_NUCLEAR = "(3,-3)"
CP_BOND = "(3,-1)"
CP_RING = "(3,+1)"
CP_CAGE = "(3,+3)"
CP_TYPES = (CP_NUCLEAR, CP_BOND, CP_RING, CP_CAGE)
CP_LABEL = {
    CP_NUCLEAR: "Nuclear (NCP)",
    CP_BOND: "Bond (BCP)",
    CP_RING: "Ring (RCP)",
    CP_CAGE: "Cage (CCP)",
}

_FLOAT = r"[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?"


def _f(t: str) -> float:
    return float(t.replace("D", "E").replace("d", "e"))


class CriticalPoint:
    __slots__ = ("index", "type", "position", "nucleus", "properties",
                 "hessian_eigenvalues", "atoms")

    def __init__(self, index: int, cp_type: str, position: np.ndarray):
        self.index = index
        self.type = cp_type
        self.position = position                      # angstrom
        self.nucleus: Optional[Tuple[int, str]] = None  # (0-based atom, symbol)
        self.properties: Dict[str, float] = {}
        self.hessian_eigenvalues: Optional[np.ndarray] = None
        self.atoms: Optional[Tuple[int, int]] = None  # for BCPs, 0-based

    # convenience accessors used by the UI and legends
    @property
    def rho(self) -> Optional[float]:
        return self.properties.get("density_of_all_electrons")

    @property
    def laplacian(self) -> Optional[float]:
        return self.properties.get("laplacian_of_electron_density")

    @property
    def ellipticity(self) -> Optional[float]:
        return self.properties.get("ellipticity_of_electron_density")

    @property
    def energy_density(self) -> Optional[float]:
        return self.properties.get("energy_density_e_r_or_h_r")

    @property
    def kinetic_g(self) -> Optional[float]:
        return self.properties.get("lagrangian_kinetic_energy_g_r")

    @property
    def potential_v(self) -> Optional[float]:
        return self.properties.get("potential_energy_density_v_r")

    def character(self) -> str:
        """Bader/Cremer-Kraka classification of an interaction.

        Reported, never inferred beyond the standard criteria:
        Laplacian < 0 -> shared (covalent); Laplacian > 0 with H(r) < 0 ->
        intermediate/partially covalent; Laplacian > 0 with H(r) > 0 -> closed
        shell (ionic, hydrogen bond, vdW).
        """
        lap, h = self.laplacian, self.energy_density
        if lap is None:
            return "unknown"
        if lap < 0:
            return "shared / covalent"
        if h is not None and h < 0:
            return "intermediate / partially covalent"
        return "closed shell"

    def as_dict(self) -> Dict[str, object]:
        return {
            "index": self.index, "type": self.type,
            "position_ang": [float(x) for x in self.position],
            "atoms": list(self.atoms) if self.atoms else None,
            "nucleus": list(self.nucleus) if self.nucleus else None,
            "rho": self.rho, "laplacian": self.laplacian,
            "ellipticity": self.ellipticity,
            "energy_density": self.energy_density,
            "character": self.character(),
        }


class CPCollection:
    def __init__(self, points: Optional[List[CriticalPoint]] = None,
                 source: Optional[str] = None):
        self.points: List[CriticalPoint] = points or []
        self.source = source
        self.paths: List[np.ndarray] = []
        self.path_meta: List[Dict[str, object]] = []

    def by_type(self, cp_type: str) -> List[CriticalPoint]:
        return [p for p in self.points if p.type == cp_type]

    def counts(self) -> Dict[str, int]:
        return {t: len(self.by_type(t)) for t in CP_TYPES}

    def poincare_hopf(self) -> Tuple[int, bool, str]:
        """Poincare-Hopf consistency: n(3,-3) - n(3,-1) + n(3,+1) - n(3,+3) = 1
        for an isolated molecule.

        A value other than 1 means the CP search missed points or found
        spurious ones -- a real, reportable defect in the topology, not a
        rendering problem.
        """
        c = self.counts()
        v = c[CP_NUCLEAR] - c[CP_BOND] + c[CP_RING] - c[CP_CAGE]
        ok = (v == 1)
        if ok:
            msg = "Poincare-Hopf relation satisfied (sum = 1)."
        else:
            msg = ("Poincare-Hopf sum = %d, expected 1. The critical-point "
                   "search is incomplete or contains spurious points "
                   "(NCP %d, BCP %d, RCP %d, CCP %d). Re-run the Multiwfn "
                   "topology search including searches from triangle and "
                   "pyramid centres." % (v, c[CP_NUCLEAR], c[CP_BOND],
                                         c[CP_RING], c[CP_CAGE]))
        return v, ok, msg

    def assign_bcp_atoms(self, numbers: Sequence[int], coords: np.ndarray,
                         max_distance: float = 3.5) -> int:
        """Attach the two nearest nuclei to every bond critical point.

        This is a *geometric assignment*, not a traced gradient path, and is
        recorded as such in the manifest.  It is the standard heuristic and is
        unambiguous whenever the BCP lies between its two atoms, which is the
        normal case.
        """
        coords = np.asarray(coords, dtype=np.float64)
        n = 0
        for cp in self.points:
            if cp.type != CP_BOND:
                continue
            d = np.linalg.norm(coords - cp.position, axis=1)
            order = np.argsort(d)
            if order.size < 2:
                continue
            a, b = int(order[0]), int(order[1])
            if d[a] > max_distance or d[b] > max_distance:
                continue
            cp.atoms = (a, b)
            n += 1
        return n

    def assign_ncp_atoms(self, coords: np.ndarray, tol: float = 0.25) -> int:
        coords = np.asarray(coords, dtype=np.float64)
        n = 0
        for cp in self.points:
            if cp.type != CP_NUCLEAR:
                continue
            d = np.linalg.norm(coords - cp.position, axis=1)
            a = int(np.argmin(d))
            if d[a] <= tol:
                cp.nucleus = (a, "")
                n += 1
        return n

    def property_names(self) -> List[str]:
        keys = set()
        for p in self.points:
            keys.update(p.properties)
        return sorted(keys)

    def as_table(self, molecule_labels: Optional[Sequence[str]] = None
                 ) -> List[Dict[str, object]]:
        rows = []
        for cp in self.points:
            d = cp.as_dict()
            if cp.atoms and molecule_labels:
                d["atom_a"] = molecule_labels[cp.atoms[0]]
                d["atom_b"] = molecule_labels[cp.atoms[1]]
            rows.append(d)
        return rows


_KEY_CLEAN = re.compile(r"[^a-z0-9]+")


def _normalise_key(name: str) -> str:
    k = name.strip().lower()
    k = k.split("(probe")[0]
    k = _KEY_CLEAN.sub("_", k).strip("_")
    return k


_CP_HEADER = re.compile(r"-{3,}\s*CP\s+(\d+),\s*Type\s+(\(3,[-+]\d\))\s*-{3,}")
_POS_ANG = re.compile(r"Position \(Angstrom\)\s*:?\s*(" + _FLOAT + r")\s+("
                      + _FLOAT + r")\s+(" + _FLOAT + r")")
_POS_BOHR = re.compile(r"Position \(Bohr\)\s*:?\s*(" + _FLOAT + r")\s+("
                       + _FLOAT + r")\s+(" + _FLOAT + r")")
_NUCLEUS = re.compile(r"Corresponding nucleus:\s*(\d+)\s*\(\s*([A-Za-z]{1,3})\s*\)")
_EIGEN = re.compile(r"Eigenvalues of Hessian:\s*(" + _FLOAT + r")\s+("
                    + _FLOAT + r")\s+(" + _FLOAT + r")")
_SIMPLE = re.compile(r"^\s*([A-Za-z][^:]{2,70}?)\s*:\s*(" + _FLOAT + r")\s*(.*)$")


def parse_cpprop(path: str) -> CPCollection:
    """Parse Multiwfn's ``CPprop.txt``.

    Positions are converted to angstrom.  All ``Name: value`` properties are
    captured generically, so a Multiwfn version that adds a new real-space
    function still round-trips into the UI without a code change.
    """
    path = os.fspath(path)
    coll = CPCollection(source=path)
    cur: Optional[CriticalPoint] = None
    in_hessian = False

    with open(path, "r", errors="replace") as fh:
        for raw in fh:
            m = _CP_HEADER.search(raw)
            if m:
                cur = CriticalPoint(int(m.group(1)), m.group(2), np.zeros(3))
                coll.points.append(cur)
                in_hessian = False
                continue
            if cur is None:
                continue

            m = _POS_ANG.search(raw)
            if m:
                cur.position = np.array([_f(m.group(1)), _f(m.group(2)),
                                         _f(m.group(3))])
                continue
            m = _POS_BOHR.search(raw)
            if m and not cur.position.any():
                cur.position = np.array([_f(m.group(1)), _f(m.group(2)),
                                         _f(m.group(3))]) * BOHR_TO_ANG
                continue
            m = _NUCLEUS.search(raw)
            if m:
                cur.nucleus = (int(m.group(1)) - 1, m.group(2).strip())
                continue
            m = _EIGEN.search(raw)
            if m:
                cur.hessian_eigenvalues = np.array(
                    [_f(m.group(1)), _f(m.group(2)), _f(m.group(3))])
                continue
            if raw.strip().startswith("Hessian matrix"):
                in_hessian = True
                continue
            if in_hessian:
                if not raw.strip() or raw.strip().startswith("Eigenvalues"):
                    in_hessian = False
                else:
                    continue

            m = _SIMPLE.match(raw)
            if m:
                key = _normalise_key(m.group(1))
                if key and not key.startswith("components_of"):
                    try:
                        cur.properties[key] = _f(m.group(2))
                    except ValueError:
                        pass

    # Ellipticity is sometimes only derivable from the Hessian eigenvalues.
    for cp in coll.points:
        if "ellipticity_of_electron_density" not in cp.properties and \
                cp.hessian_eigenvalues is not None:
            ev = np.sort(cp.hessian_eigenvalues)
            if abs(ev[1]) > 1e-12:
                cp.properties["ellipticity_of_electron_density"] = \
                    float(ev[0] / ev[1] - 1.0)
    return coll


_CDFT_ROW = re.compile(
    r"^\s*(\d+)\s*\(\s*([A-Za-z]{1,3})\s*\)\s*((?:" + _FLOAT + r"\s+)*"
    + _FLOAT + r")\s*$")
_CDFT_HEADER = re.compile(r"^\s*Atom\s+(.+?)\s*$")

#: Column header text -> canonical key, per Multiwfn table.
_CDFT_COLUMNS = {
    "q(N)": "q_n", "q(N+1)": "q_np1", "q(N-1)": "q_nm1",
    "f-": "f_minus", "f+": "f_plus", "f0": "f_zero", "CDD": "dual_descriptor",
    "Electrophilicity": "electrophilicity", "Nucleophilicity": "nucleophilicity",
    "s-": "s_minus", "s+": "s_plus", "s0": "s_zero",
    "s+/s-": "rel_electrophilicity", "s-/s+": "rel_nucleophilicity",
    "s(2)": "hyper_softness",
}


class CDFTResult:
    """Condensed conceptual-DFT quantities from Multiwfn's ``CDFT.txt``."""

    def __init__(self, path: str):
        self.source = path
        self.partition = "Hirshfeld"
        self.n_atoms = 0
        self.symbols: List[str] = []
        self.columns: Dict[str, np.ndarray] = {}
        self.globals: Dict[str, Dict[str, float]] = {}

    def get(self, key: str) -> Optional[np.ndarray]:
        return self.columns.get(key)

    def has_fukui(self) -> bool:
        return "f_plus" in self.columns and "f_minus" in self.columns

    def available(self) -> List[str]:
        return sorted(self.columns)

    def as_rows(self) -> List[Dict[str, object]]:
        keys = self.available()
        rows = []
        for i in range(self.n_atoms):
            r: Dict[str, object] = {"index": i,
                                    "element": self.symbols[i] if i < len(self.symbols) else ""}
            for k in keys:
                r[k] = float(self.columns[k][i])
            rows.append(r)
        return rows

    def summary(self) -> Dict[str, object]:
        return {"source": self.source, "partition": self.partition,
                "n_atoms": self.n_atoms, "columns": self.available(),
                "globals": {k: v.get("ev", v.get("value"))
                            for k, v in self.globals.items()}}


def parse_cdft(path: str) -> CDFTResult:
    """Parse Multiwfn's ``CDFT.txt``.

    The file holds several independent tables (condensed Fukui functions,
    local electrophilicity/nucleophilicity, local softness) followed by the
    global indices.  Each table is matched to its own header row, so columns
    are never silently mixed between tables.
    """
    path = os.fspath(path)
    res = CDFTResult(path)
    with open(path, "r", errors="replace") as fh:
        lines = fh.read().splitlines()

    cur_cols: List[str] = []
    pending: Dict[str, List[float]] = {}
    symbols: List[str] = []

    def flush():
        for name, vals in pending.items():
            if vals:
                res.columns[name] = np.array(vals, dtype=np.float64)
        pending.clear()

    for raw in lines:
        if "condensed Fukui" in raw and "charges" in raw:
            res.partition = raw.strip().split(" charges")[0].strip()

        mh = _CDFT_HEADER.match(raw)
        if mh and not _CDFT_ROW.match(raw):
            flush()
            heads = mh.group(1).split()
            cur_cols = [_CDFT_COLUMNS.get(h, _normalise_key(h)) for h in heads]
            pending = {c: [] for c in cur_cols}
            continue

        mr = _CDFT_ROW.match(raw)
        if mr and cur_cols:
            idx = int(mr.group(1)) - 1
            vals = [_f(x) for x in mr.group(3).split()]
            if idx == len(symbols):
                symbols.append(mr.group(2).strip())
            for c, v in zip(cur_cols, vals):
                pending.setdefault(c, []).append(v)
            continue

        # Global indices:  "Hardness (=fundamental gap):  0.2335 Hartree, 6.35 eV"
        mg = re.match(r"^\s*([A-Za-z][^:]{1,60}?)\s*:\s*(" + _FLOAT
                      + r")\s*(Hartree(?:\^-?\d)?|eV|a\.u\.)?"
                      r"(?:\s*,\s*(" + _FLOAT + r")\s*(eV(?:\^-?\d)?))?", raw)
        if mg and not mh:
            key = _normalise_key(mg.group(1))
            entry: Dict[str, float] = {"value": _f(mg.group(2))}
            if mg.group(3):
                entry["unit"] = mg.group(3)  # type: ignore[assignment]
            if mg.group(4):
                entry["ev"] = _f(mg.group(4))
            if key:
                res.globals[key] = entry
    flush()

    if not res.columns:
        raise ValueError("No condensed CDFT table found in '%s'." % path)
    res.symbols = symbols
    res.n_atoms = max(len(v) for v in res.columns.values())
    # Trim any table that was shorter than the longest (defensive).
    for k, v in list(res.columns.items()):
        if v.shape[0] != res.n_atoms:
            del res.columns[k]
    if "dual_descriptor" not in res.columns and res.has_fukui():
        res.columns["dual_descriptor"] = (res.columns["f_plus"]
                                          - res.columns["f_minus"])
    return res


# ---------------------------------------------------------------------------
# Bond paths
# ---------------------------------------------------------------------------
def parse_paths(path: str, in_bohr: Optional[bool] = None
                ) -> Tuple[List[np.ndarray], Dict[str, object]]:
    """Read traced gradient paths exported by Multiwfn.

    Two export flavours are accepted:

    * ``paths.pdb``  -- one residue/chain per path, atoms are path points.
    * ``paths.txt``  -- blocks of ``x y z`` triples separated by blank lines or
      by a header line containing the word "path".

    Coordinates in ``paths.txt`` are in bohr in every Multiwfn version seen so
    far; ``in_bohr`` overrides the autodetection if that ever changes.
    """
    path = os.fspath(path)
    ext = os.path.splitext(path)[1].lower()
    meta: Dict[str, object] = {"source": path, "format": ext}
    paths: List[np.ndarray] = []

    if ext == ".pdb":
        groups: Dict[str, List[List[float]]] = {}
        order: List[str] = []
        with open(path, "r", errors="replace") as fh:
            for ln in fh:
                if not ln.startswith(("ATOM", "HETATM")):
                    continue
                try:
                    key = ln[21:27].strip() or ln[22:26].strip() or "0"
                    x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                except ValueError:
                    continue
                if key not in groups:
                    groups[key] = []
                    order.append(key)
                groups[key].append([x, y, z])
        paths = [np.array(groups[k]) for k in order if len(groups[k]) >= 2]
        meta["units"] = "angstrom"   # PDB is always angstrom
        return paths, meta

    conv = BOHR_TO_ANG if (in_bohr is None or in_bohr) else 1.0
    cur: List[List[float]] = []
    with open(path, "r", errors="replace") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or re.match(r"^[A-Za-z#]", s):
                if len(cur) >= 2:
                    paths.append(np.array(cur) * conv)
                cur = []
                continue
            p = s.split()
            try:
                vals = [float(x) for x in p]
            except ValueError:
                if len(cur) >= 2:
                    paths.append(np.array(cur) * conv)
                cur = []
                continue
            if len(vals) >= 3:
                cur.append(vals[-3:] if len(vals) > 3 else vals[:3])
    if len(cur) >= 2:
        paths.append(np.array(cur) * conv)
    meta["units"] = "bohr->angstrom" if conv != 1.0 else "angstrom"
    meta["n_paths"] = len(paths)
    return paths, meta


def bond_path_proxy(cp: CriticalPoint, coords: np.ndarray,
                    samples: int = 24) -> Optional[np.ndarray]:
    """A smooth curve nucleus -> BCP -> nucleus.

    **This is not a traced gradient path.**  It is a quadratic Bezier that
    passes exactly through the bond critical point, which reproduces the shape
    of a real bond path closely for ordinary bonds but is an approximation.
    Objects built from it are tagged ``traced=False`` and the legend says so.
    """
    if cp.type != CP_BOND or cp.atoms is None:
        return None
    a = np.asarray(coords[cp.atoms[0]], dtype=np.float64)
    b = np.asarray(coords[cp.atoms[1]], dtype=np.float64)
    p = np.asarray(cp.position, dtype=np.float64)
    # Control point chosen so the quadratic Bezier passes through p at t=0.5.
    ctrl = 2.0 * p - 0.5 * (a + b)
    t = np.linspace(0.0, 1.0, max(3, samples))[:, None]
    return (1 - t) ** 2 * a + 2 * (1 - t) * t * ctrl + t ** 2 * b


def parse_nci_scatter(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """Read a two-column ``sign(lambda2)rho  RDG`` scatter export."""
    xs, ys = [], []
    with open(path, "r", errors="replace") as fh:
        for ln in fh:
            p = ln.split()
            if len(p) < 2:
                continue
            try:
                xs.append(_f(p[0]))
                ys.append(_f(p[1]))
            except ValueError:
                continue
    return np.array(xs), np.array(ys)
