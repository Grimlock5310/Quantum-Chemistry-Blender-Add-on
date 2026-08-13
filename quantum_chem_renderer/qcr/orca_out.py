"""Parser for ORCA ``.out`` files (validated against ORCA 6.1.x, tolerant of 5.x).

Only text output is parsed.  ORCA's binary ``.gbw`` is *never* touched
directly -- that is what ``orca_plot`` and ``orca_2mkl`` are for; see
:mod:`qcr.tools`.

Everything returned is either present in the file or ``None``.  The parser
never estimates a missing quantity, because a plausible-looking invented
HOMO index is far more damaging than an empty panel in the UI.
"""

from __future__ import annotations

import os
import re
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import elements
from .units import HARTREE_TO_EV

_FLOAT = r"[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?"


def _f(tok: str) -> float:
    return float(tok.replace("D", "E").replace("d", "e"))


class Orbital:
    __slots__ = ("index", "occupation", "energy_eh", "energy_ev", "spin")

    def __init__(self, index: int, occupation: float, energy_eh: float,
                 energy_ev: float, spin: str = "restricted"):
        self.index = index
        self.occupation = occupation
        self.energy_eh = energy_eh
        self.energy_ev = energy_ev
        self.spin = spin

    def as_dict(self) -> Dict[str, object]:
        return {"index": self.index, "occupation": self.occupation,
                "energy_eh": self.energy_eh, "energy_ev": self.energy_ev,
                "spin": self.spin}


class ExcitedState:
    __slots__ = ("index", "energy_ev", "energy_cm", "wavelength_nm", "fosc",
                 "mult", "s2", "contributions", "label", "rot_strength")

    def __init__(self, index: int):
        self.index = index
        self.energy_ev: Optional[float] = None
        self.energy_cm: Optional[float] = None
        self.wavelength_nm: Optional[float] = None
        self.fosc: Optional[float] = None
        self.mult: Optional[int] = None
        self.s2: Optional[float] = None
        self.label: str = ""
        self.rot_strength: Optional[float] = None
        #: list of (from_mo, from_spin, to_mo, to_spin, weight)
        self.contributions: List[Tuple[int, str, int, str, float]] = []

    def dominant(self, n: int = 3) -> List[Tuple[int, str, int, str, float]]:
        return sorted(self.contributions, key=lambda c: -c[4])[:n]

    def describe(self) -> str:
        if not self.contributions:
            return "S%d" % self.index
        f, fs, t, ts, w = self.dominant(1)[0]
        return "S%d  %d%s->%d%s (%.0f%%)" % (self.index, f, fs, t, ts, 100 * w)

    def as_dict(self) -> Dict[str, object]:
        return {"index": self.index, "label": self.label,
                "energy_ev": self.energy_ev, "energy_cm": self.energy_cm,
                "wavelength_nm": self.wavelength_nm, "fosc": self.fosc,
                "mult": self.mult,
                "contributions": [
                    {"from": c[0], "from_spin": c[1], "to": c[2],
                     "to_spin": c[3], "weight": c[4]}
                    for c in sorted(self.contributions, key=lambda x: -x[4])[:12]],
                }


class OrcaOutput:
    """Everything the add-on needs from one ORCA job."""

    def __init__(self, path: str):
        self.path = path
        self.basename = os.path.splitext(os.path.basename(path))[0]
        self.version: Optional[str] = None
        self.normal_termination: Optional[bool] = None
        self.wall_time: Optional[str] = None

        self.charge: Optional[int] = None
        self.multiplicity: Optional[int] = None
        self.n_electrons: Optional[int] = None
        self.n_alpha: Optional[int] = None
        self.n_beta: Optional[int] = None
        self.basis_dimension: Optional[int] = None
        self.unrestricted: bool = False

        self.method: Optional[str] = None
        self.functional: Optional[str] = None
        self.basis_sets: List[str] = []
        self.aux_basis: Optional[str] = None
        self.dispersion: Optional[str] = None
        self.solvent_model: Optional[str] = None
        self.solvent: Optional[str] = None
        self.keywords: List[str] = []
        self.input_lines: List[str] = []
        self.ecp_atoms: List[str] = []

        self.numbers: Optional[np.ndarray] = None
        self.coords: Optional[np.ndarray] = None   # angstrom

        self.orbitals: List[Orbital] = []
        self.orbitals_beta: List[Orbital] = []
        self.final_energy: Optional[float] = None
        self.dipole_total: Optional[float] = None

        self.charges: Dict[str, np.ndarray] = {}
        self.spin_populations: Dict[str, np.ndarray] = {}
        self.mayer_bond_orders: Dict[Tuple[int, int], float] = {}
        self.mayer_valences: Optional[np.ndarray] = None

        self.excited_states: List[ExcitedState] = []
        self.tddft_method: Optional[str] = None
        self.n_roots: Optional[int] = None

        self.job_types: List[str] = []
        self.warnings: List[str] = []

    # -- derived ----------------------------------------------------------
    def homo_index(self, spin: str = "alpha") -> Optional[int]:
        """Index of the highest occupied MO, taken from the occupation column.

        Deriving it from the occupations (rather than from N/2) is what makes
        this correct in the presence of ECPs, fractional occupations and
        unrestricted references.
        """
        orbs = self.orbitals_beta if (spin == "beta" and self.orbitals_beta) \
            else self.orbitals
        occ = [o for o in orbs if o.occupation > 1e-6]
        return occ[-1].index if occ else None

    def lumo_index(self, spin: str = "alpha") -> Optional[int]:
        orbs = self.orbitals_beta if (spin == "beta" and self.orbitals_beta) \
            else self.orbitals
        vir = [o for o in orbs if o.occupation <= 1e-6]
        return vir[0].index if vir else None

    def orbital(self, index: int, spin: str = "alpha") -> Optional[Orbital]:
        orbs = self.orbitals_beta if (spin == "beta" and self.orbitals_beta) \
            else self.orbitals
        for o in orbs:
            if o.index == index:
                return o
        return None

    def gap_ev(self) -> Optional[float]:
        h, l = self.homo_index(), self.lumo_index()
        if h is None or l is None:
            return None
        oh, ol = self.orbital(h), self.orbital(l)
        if oh is None or ol is None:
            return None
        return ol.energy_ev - oh.energy_ev

    def level_of_theory(self) -> str:
        bits = []
        if self.functional:
            bits.append(self.functional)
        elif self.method:
            bits.append(self.method)
        if self.dispersion:
            bits.append(self.dispersion)
        basis = "/".join(dict.fromkeys(self.basis_sets)) if self.basis_sets else ""
        head = "-".join(bits) if bits else "?"
        out = head + ("/" + basis if basis else "")
        if self.solvent_model:
            out += " (%s%s)" % (self.solvent_model,
                                ", " + self.solvent if self.solvent else "")
        else:
            out += " (gas phase)"
        return out

    def available_charge_schemes(self) -> List[str]:
        return sorted(self.charges)

    def summary(self) -> Dict[str, object]:
        return {
            "path": self.path,
            "orca_version": self.version,
            "normal_termination": self.normal_termination,
            "job_types": list(self.job_types),
            "charge": self.charge,
            "multiplicity": self.multiplicity,
            "n_electrons": self.n_electrons,
            "unrestricted": self.unrestricted,
            "level_of_theory": self.level_of_theory(),
            "n_atoms": int(self.numbers.shape[0]) if self.numbers is not None else None,
            "homo_index": self.homo_index(),
            "lumo_index": self.lumo_index(),
            "gap_ev": self.gap_ev(),
            "final_energy_eh": self.final_energy,
            "charge_schemes": self.available_charge_schemes(),
            "n_excited_states": len(self.excited_states),
            "n_mayer_bonds": len(self.mayer_bond_orders),
            "warnings": list(self.warnings),
        }


# ---------------------------------------------------------------------------
# Section helpers
# ---------------------------------------------------------------------------
def _iter_charge_block(lines: List[str], start: int, natoms_hint: Optional[int],
                       with_spin: bool) -> Tuple[List[float], List[float], int]:
    """Parse ``  0 Pd:   0.222139 [ 0.0 ]`` style rows until the block ends."""
    charges: List[float] = []
    spins: List[float] = []
    i = start
    pat = re.compile(
        r"^\s*(\d+)\s+([A-Za-z]{1,3})\s*:?\s+(" + _FLOAT + r")"
        r"(?:\s+(" + _FLOAT + r"))?\s*$")
    while i < len(lines):
        m = pat.match(lines[i])
        if m:
            charges.append(_f(m.group(3)))
            if with_spin and m.group(4) is not None:
                spins.append(_f(m.group(4)))
            i += 1
            continue
        if charges:
            break
        if i - start > 8:
            break
        i += 1
    if natoms_hint and charges and len(charges) > natoms_hint:
        charges = charges[:natoms_hint]
        spins = spins[:natoms_hint]
    return charges, spins, i


def parse(path: str, max_bytes: Optional[int] = None) -> OrcaOutput:
    """Parse an ORCA output file."""
    path = os.fspath(path)
    out = OrcaOutput(path)
    with open(path, "r", errors="replace") as fh:
        text = fh.read(max_bytes) if max_bytes else fh.read()
    lines = text.splitlines()
    n = len(lines)

    # --- header / termination -------------------------------------------
    m = re.search(r"Program Version\s+(\S+)", text)
    if m:
        out.version = m.group(1)
    out.normal_termination = "ORCA TERMINATED NORMALLY" in text
    m = re.search(r"TOTAL RUN TIME:\s*(.+)", text)
    if m:
        out.wall_time = m.group(1).strip()
    if "aborting the run" in text or "ORCA finished by error" in text:
        out.warnings.append("ORCA reported an error and aborted.")

    # --- echoed input ----------------------------------------------------
    for ln in lines:
        m = re.match(r"^\|\s*\d+>\s?(.*)$", ln)
        if m:
            src = m.group(1).rstrip()
            out.input_lines.append(src)
            s = src.strip()
            if s.startswith("!"):
                out.keywords.extend(s[1:].split())
    kw_upper = [k.upper() for k in out.keywords]

    # --- electronic structure settings -----------------------------------
    for pat, attr, cast in (
        (r"Total Charge\s+Charge\s+\.+\s*(-?\d+)", "charge", int),
        (r"Multiplicity\s+Mult\s+\.+\s*(\d+)", "multiplicity", int),
        (r"Number of Electrons\s+NEL\s+\.+\s*(\d+)", "n_electrons", int),
        (r"Basis Dimension\s+Dim\s+\.+\s*(\d+)", "basis_dimension", int),
    ):
        m = re.search(pat, text)
        if m:
            setattr(out, attr, cast(m.group(1)))

    if re.search(r"Hartree-Fock type\s+HFTyp\s+\.+\s*UHF", text) or \
            "SPIN UP ORBITALS" in text or "UKS" in kw_upper or "UHF" in kw_upper:
        out.unrestricted = True

    m = re.search(r"Density Functional\s+Method\s+\.+\s*(\S+)", text)
    if m:
        out.method = "DFT"
    for k in out.keywords:
        ku = k.upper()
        if ku in ("PBE0", "B3LYP", "TPSSH", "M06", "M062X", "WB97X", "WB97X-D3",
                  "CAM-B3LYP", "PBE", "BP86", "B97-3C", "R2SCAN-3C", "TPSS",
                  "B3LYP/G", "M06L", "SCANFUNC", "R2SCAN", "WB97M-V", "PW6B95",
                  "BHANDHLYP", "REVPBE", "B2PLYP", "DSD-BLYP", "HF"):
            out.functional = k
            break
    if out.functional is None:
        m = re.search(r"Exchange Functional\s+Exchange\s+\.+\s*(\S+)", text)
        m2 = re.search(r"Correlation Functional\s+Correlation\s+\.+\s*(\S+)", text)
        if m and m2:
            out.functional = "%s%s" % (m.group(1), m2.group(1))
    for k in out.keywords:
        if k.upper() in ("D3BJ", "D3", "D4", "D3ZERO"):
            out.dispersion = k.upper()
            break
    out.basis_sets = re.findall(r"Your calculation utilizes the basis:\s*(\S+)", text)
    m = re.search(r"Your calculation utilizes the auxiliary basis:\s*(\S+)", text)
    if m:
        out.aux_basis = m.group(1)
    if not out.basis_sets:
        for k in out.keywords:
            if re.match(r"^(def2|ma-def2|cc-p|aug-cc|6-31|6-311|STO-|pc-|ZORA-|SARC)",
                        k, re.I):
                out.basis_sets.append(k)
    m = re.search(r"CPCM\s*\(([^)]+)\)", text)
    if m:
        out.solvent_model, out.solvent = "CPCM", m.group(1)
    elif re.search(r"\bSMD\b", text) and re.search(r"SMD[Ss]olvent\s*\"?([A-Za-z0-9_ ]+)", text):
        mm = re.search(r"SMD[Ss]olvent\s*\"?([A-Za-z0-9_ ]+)", text)
        out.solvent_model, out.solvent = "SMD", mm.group(1).strip().strip('"')
    elif "CPCM" in kw_upper:
        out.solvent_model = "CPCM"
    for mm in re.finditer(r"ECP parameters for\s+(\S+)", text):
        out.ecp_atoms.append(mm.group(1))
    if "ECP PARAMETER INFORMATION" in text and not out.ecp_atoms:
        out.ecp_atoms.append("(see output)")

    # --- job type --------------------------------------------------------
    if "GEOMETRY OPTIMIZATION CYCLE" in text or "OPT" in kw_upper:
        out.job_types.append("optimization")
    if "VIBRATIONAL FREQUENCIES" in text or "FREQ" in kw_upper:
        out.job_types.append("frequency")
    if "TD-DFT" in text and ("EXCITED STATES" in text or "ABSORPTION SPECTRUM" in text):
        out.job_types.append("tddft")
    if not out.job_types:
        out.job_types.append("single_point")

    # --- geometry (take the last Cartesian block) ------------------------
    geom_starts = [i for i, ln in enumerate(lines)
                   if ln.strip() == "CARTESIAN COORDINATES (ANGSTROEM)"]
    if geom_starts:
        i = geom_starts[-1] + 1
        while i < n and set(lines[i].strip()) <= {"-"} and lines[i].strip():
            i += 1
        nums, xyz = [], []
        pat = re.compile(r"^\s*([A-Za-z]{1,3})\s+(" + _FLOAT + r")\s+("
                         + _FLOAT + r")\s+(" + _FLOAT + r")\s*$")
        while i < n:
            m = pat.match(lines[i])
            if not m:
                if nums:
                    break
                if lines[i].strip() == "" and not nums:
                    i += 1
                    continue
                break
            z = elements.parse_element_field(m.group(1))
            nums.append(z if z is not None else 0)
            xyz.append([_f(m.group(2)), _f(m.group(3)), _f(m.group(4))])
            i += 1
        if nums:
            out.numbers = np.array(nums, dtype=np.int32)
            out.coords = np.array(xyz, dtype=np.float64)
    natoms = int(out.numbers.shape[0]) if out.numbers is not None else None

    # --- orbital energies ------------------------------------------------
    orb_starts = [i for i, ln in enumerate(lines) if ln.strip() == "ORBITAL ENERGIES"]
    if orb_starts:
        alpha, beta = _parse_orbital_block(lines, orb_starts[-1])
        out.orbitals, out.orbitals_beta = alpha, beta
        if beta:
            out.unrestricted = True
    if out.orbitals:
        occ_a = sum(1 for o in out.orbitals if o.occupation > 1e-6)
        out.n_alpha = occ_a
        out.n_beta = (sum(1 for o in out.orbitals_beta if o.occupation > 1e-6)
                      if out.orbitals_beta else occ_a)

    m = re.search(r"FINAL SINGLE POINT ENERGY\s+(" + _FLOAT + r")", text)
    if m:
        out.final_energy = _f(m.group(1))
    m = re.search(r"Magnitude \(a\.u\.\)\s*:\s*(" + _FLOAT + r")", text)
    if m:
        out.dipole_total = _f(m.group(1))

    # --- population analyses ---------------------------------------------
    charge_headers = (
        ("MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS", "mulliken", True),
        ("MULLIKEN ATOMIC CHARGES", "mulliken", False),
        ("LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS", "loewdin", True),
        ("LOEWDIN ATOMIC CHARGES", "loewdin", False),
        ("CHELPG Charges", "chelpg", False),
        ("MBIS ANALYSIS", "mbis", False),
    )
    for i, raw in enumerate(lines):
        ln = raw.strip()
        for header, name, with_spin in charge_headers:
            if ln == header or ln.startswith(header):
                q, s, _ = _iter_charge_block(lines, i + 1, natoms, with_spin)
                if q and (name not in out.charges or len(q) > len(out.charges[name])):
                    out.charges[name] = np.array(q)
                    if s:
                        out.spin_populations[name] = np.array(s)
                break

    # Hirshfeld uses its own table layout.
    for i, raw in enumerate(lines):
        if raw.strip() == "HIRSHFELD ANALYSIS":
            j = i
            while j < min(i + 12, n) and "ATOM" not in lines[j]:
                j += 1
            q, s = [], []
            pat = re.compile(r"^\s*(\d+)\s+([A-Za-z]{1,3})\s+(" + _FLOAT
                             + r")\s+(" + _FLOAT + r")\s*$")
            k = j + 1
            while k < n:
                m = pat.match(lines[k])
                if not m:
                    if q:
                        break
                    if k - j > 4:
                        break
                    k += 1
                    continue
                q.append(_f(m.group(3)))
                s.append(_f(m.group(4)))
                k += 1
            if q:
                out.charges["hirshfeld"] = np.array(q)
                out.spin_populations["hirshfeld"] = np.array(s)

    # --- Mayer -----------------------------------------------------------
    m = re.search(r"Mayer bond orders larger than\s*" + _FLOAT, text)
    if m:
        seg = text[m.end():]
        stop = re.search(r"\n\s*\n\s*\n|\n\s*-{10,}", seg)
        if stop:
            seg = seg[:stop.start()]
        for mm in re.finditer(
                r"B\(\s*(\d+)\s*-\s*[A-Za-z]{1,3}\s*,\s*(\d+)\s*-\s*[A-Za-z]{1,3}\s*\)\s*:\s*("
                + _FLOAT + r")", seg):
            a, b, bo = int(mm.group(1)), int(mm.group(2)), _f(mm.group(3))
            out.mayer_bond_orders[(min(a, b), max(a, b))] = bo
    mi = text.find("* MAYER POPULATION ANALYSIS *")
    if mi >= 0:
        seg_lines = text[mi:].splitlines()
        vals = []
        pat = re.compile(r"^\s*(\d+)\s+([A-Za-z]{1,3})\s+((?:" + _FLOAT + r"\s+){4,6}"
                         + _FLOAT + r")\s*$")
        for ln in seg_lines[:6 + (natoms or 0) + 12]:
            mm = pat.match(ln)
            if mm:
                nums = [_f(x) for x in mm.group(3).split()]
                if len(nums) >= 4:
                    vals.append(nums[3])   # VA = Mayer total valence
        if vals:
            out.mayer_valences = np.array(vals)

    # --- TD-DFT ----------------------------------------------------------
    _parse_tddft(lines, text, out)

    return out


def _parse_orbital_block(lines: List[str], start: int
                         ) -> Tuple[List[Orbital], List[Orbital]]:
    alpha: List[Orbital] = []
    beta: List[Orbital] = []
    target = alpha
    pat = re.compile(r"^\s*(\d+)\s+(" + _FLOAT + r")\s+(" + _FLOAT
                     + r")\s+(" + _FLOAT + r")\s*$")
    i = start + 1
    seen_any = False
    blank_run = 0
    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if "SPIN UP ORBITALS" in s:
            target = alpha
            i += 1
            continue
        if "SPIN DOWN ORBITALS" in s:
            target = beta
            i += 1
            continue
        m = pat.match(ln)
        if m:
            seen_any = True
            blank_run = 0
            spin = "alpha" if target is alpha else "beta"
            target.append(Orbital(int(m.group(1)), _f(m.group(2)),
                                  _f(m.group(3)), _f(m.group(4)), spin))
            i += 1
            continue
        if not s:
            blank_run += 1
            if seen_any and blank_run >= 2:
                break
            i += 1
            continue
        if s.startswith("NO") or set(s) <= {"-"} or s.startswith("*"):
            i += 1
            continue
        if seen_any:
            break
        i += 1
        if i - start > 40:
            break
    if not beta:
        for o in alpha:
            o.spin = "restricted"
    return alpha, beta


_TD_STATE = re.compile(
    r"^\s*STATE\s+(\d+)\s*:\s*E=\s*(" + _FLOAT + r")\s*au\s+(" + _FLOAT
    + r")\s*eV\s+(" + _FLOAT + r")\s*cm\*\*-1(?:.*?<S\*\*2>\s*=\s*(" + _FLOAT
    + r"))?(?:.*?Mult\s+(\d+))?", re.I)
_TD_CONTRIB = re.compile(
    r"^\s*(\d+)([ab])?\s*->\s*(\d+)([ab])?\s*:\s*(" + _FLOAT + r")")


def _parse_tddft(lines: List[str], text: str, out: OrcaOutput) -> None:
    m = re.search(r"Number of roots to be determined\s*\.+\s*(\d+)", text)
    if m:
        out.n_roots = int(m.group(1))
    if "TD-DFT/TDA EXCITED STATES" in text:
        out.tddft_method = "TDA"
    elif "TD-DFT EXCITED STATES" in text:
        out.tddft_method = "TD-DFT"
    elif "sTDA" in text:
        out.tddft_method = "sTDA"

    states: Dict[int, ExcitedState] = {}
    cur: Optional[ExcitedState] = None
    for ln in lines:
        m = _TD_STATE.match(ln)
        if m:
            idx = int(m.group(1))
            cur = states.setdefault(idx, ExcitedState(idx))
            cur.energy_ev = _f(m.group(3))
            cur.energy_cm = _f(m.group(4))
            if m.group(5):
                cur.s2 = _f(m.group(5))
            if m.group(6):
                cur.mult = int(m.group(6))
            if cur.energy_cm:
                cur.wavelength_nm = 1.0e7 / cur.energy_cm
            continue
        if cur is not None:
            mc = _TD_CONTRIB.match(ln)
            if mc:
                cur.contributions.append(
                    (int(mc.group(1)), mc.group(2) or "a",
                     int(mc.group(3)), mc.group(4) or "a", _f(mc.group(5))))
            elif ln.strip() == "":
                cur = None

    _parse_absorption(lines, states)
    out.excited_states = [states[k] for k in sorted(states)]
    if out.excited_states and "tddft" not in out.job_types:
        out.job_types.append("tddft")


def _parse_absorption(lines: List[str], states: Dict[int, ExcitedState]) -> None:
    """Read the electric-dipole absorption table.

    Handles both the ORCA <=5 layout (``State Energy Wavelength fosc T2 ...``)
    and the ORCA 6 layout (``Transition ... fosc(D2) D2 DX DY DZ``), because
    relying on one of them is exactly how spectra silently go missing after an
    ORCA upgrade.
    """
    header_idx = [i for i, ln in enumerate(lines)
                  if "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE" in ln]
    if not header_idx:
        header_idx = [i for i, ln in enumerate(lines)
                      if "ABSORPTION SPECTRUM" in ln and "VELOCITY" not in ln]
    if not header_idx:
        return
    i = header_idx[0] + 1
    n = len(lines)
    seen = 0
    while i < n:
        ln = lines[i]
        s = ln.strip()
        i += 1
        if not s:
            if seen:
                break
            continue
        if set(s) <= {"-"} or s.startswith("Transition") or s.startswith("State") \
                or s.startswith("(") or "Energy" in s or "Wavelength" in s:
            continue
        if "->" in s:
            # ORCA 6:  0-1A  ->  N-1A   E(eV) E(cm-1) nm  fosc  D2 ...
            parts = s.split()
            try:
                arrow = parts.index("->")
            except ValueError:
                continue
            to_label = parts[arrow + 1]
            mnum = re.match(r"(\d+)", to_label)
            if not mnum:
                continue
            idx = int(mnum.group(1))
            nums = parts[arrow + 2:]
            try:
                vals = [_f(x) for x in nums[:4]]
            except ValueError:
                continue
            if len(vals) < 4:
                continue
            ev, cm, nm_, fosc = vals[0], vals[1], vals[2], vals[3]
        else:
            parts = s.split()
            if len(parts) < 4:
                continue
            try:
                idx = int(parts[0])
                cm = _f(parts[1])
                nm_ = _f(parts[2])
                fosc = _f(parts[3])
            except ValueError:
                continue
            ev = cm / 8065.543937
        st = states.setdefault(idx, ExcitedState(idx))
        st.fosc = fosc
        if st.energy_ev is None:
            st.energy_ev = ev
        if st.energy_cm is None:
            st.energy_cm = cm
        st.wavelength_nm = nm_
        if not st.label:
            st.label = s.split("->")[1].strip().split()[0] if "->" in s else str(idx)
        seen += 1


def parse_header(path: str) -> Dict[str, object]:
    """Fast classification pass: reads only the first ~400 kB."""
    o = parse(path, max_bytes=400_000)
    return o.summary()


def mayer_from_output(o: OrcaOutput) -> Dict[Tuple[int, int], float]:
    return dict(o.mayer_bond_orders)
