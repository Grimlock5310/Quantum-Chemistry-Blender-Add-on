"""Project ingestion: scan a folder, group files into jobs, report what can be
visualised and -- just as importantly -- what cannot and why.

The scan is strictly read-only.  Nothing in the calculation folder is created,
renamed or modified; derived files go to the configured cache directory.

Classification is evidence-based: a job is called "the N+1 species" because
its ORCA output reports one more electron and a charge one lower than the
reference, not because its filename contains ``Np1``.  Filename hints are used
only to *order* candidates when the evidence is ambiguous.
"""

from __future__ import annotations

import os
import re
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from . import cube as qcube
from . import elements, orca_out, paths as qpaths

# Extensions we care about, grouped by meaning.
EXT_ORCA_OUT = (".out", ".log")
EXT_BINARY = (".gbw", ".cis", ".scfp", ".scfr", ".densities", ".densitiesinfo",
              ".nto", ".unso")
EXT_WAVEFUNCTION = (".wfn", ".wfx", ".mkl", ".molden.input", ".molden",
                    ".input", ".fch", ".fchk")
EXT_CUBE = (".cube", ".cub")
EXT_GEOMETRY = (".xyz", ".pdb", ".cif")
EXT_DATA = (".dat", ".csv", ".json", ".txt", ".stk")

ALL_EXTENSIONS = tuple(sorted(set(
    EXT_ORCA_OUT + EXT_BINARY + EXT_WAVEFUNCTION + EXT_CUBE + EXT_GEOMETRY
    + EXT_DATA)))

#: Multi-part suffixes that must be stripped as a unit to recover the job stem.
_COMPOUND_SUFFIXES = (
    ".molden.input", ".property.txt", ".out.abs.dat", ".out.abs.stk",
    ".out.cd.dat", ".out.cd.stk", ".densitiesinfo", ".tddftguess.gbw",
)

ROLE_REFERENCE = "N"
ROLE_PLUS = "N+1"
ROLE_MINUS = "N-1"
ROLE_TDDFT = "tddft"
ROLE_FRAGMENT = "fragment"
ROLE_OTHER = "other"

#: File types that make a group of files an actual *calculation*.  Without one
#: of these, a shared basename is a coincidence (``summary.csv`` and
#: ``summary.json`` are not a job).
_CALCULATION_SUFFIXES = (".out", ".log", ".gbw", ".wfn", ".wfx",
                         ".molden.input", ".mkl", ".fchk", ".fch")

#: ORCA writes one auxiliary single-atom job per element for Hirshfeld
#: reference densities, named ``<parent>_atom<N>``.  They are real ORCA
#: outputs but they are not the user's chemistry.
_FRAGMENT_STEM = re.compile(r"^(?P<parent>.+)_atom\d+$", re.I)

_ORCA_SIGNATURES = ("* O   R   C   A *", "Program Version", "ORCA TERMINATED",
                    "This ORCA versions uses", "Directorship and core code")


def is_orca_output(path: str, probe_bytes: int = 20000) -> bool:
    """Cheap check that a ``.out``/``.log`` really is an ORCA output.

    Calculation folders are full of ``.log`` files from wrapper scripts and
    from Multiwfn; parsing those as ORCA output produced convincing-looking
    empty jobs, which is worse than ignoring them.
    """
    try:
        with open(qpaths.extended(path), "r", errors="replace") as fh:
            head = fh.read(probe_bytes)
    except OSError:
        return False
    return any(sig in head for sig in _ORCA_SIGNATURES)


def split_stem(filename: str) -> Tuple[str, str]:
    """Split a filename into (stem, suffix), honouring compound suffixes."""
    low = filename.lower()
    for suf in _COMPOUND_SUFFIXES:
        if low.endswith(suf):
            return filename[: -len(suf)], filename[-len(suf):]
    stem, ext = os.path.splitext(filename)
    return stem, ext


class FileEntry:
    __slots__ = ("path", "name", "stem", "suffix", "size", "mtime")

    def __init__(self, path: str):
        self.path = path
        self.name = os.path.basename(path)
        self.stem, self.suffix = split_stem(self.name)
        try:
            st = os.stat(qpaths.extended(path))
            self.size = st.st_size
            self.mtime = st.st_mtime
        except OSError:
            self.size = 0
            self.mtime = 0.0

    def __repr__(self) -> str:  # pragma: no cover
        return "<FileEntry %s>" % self.name


class Job:
    """All files sharing one basename, plus what was parsed from them."""

    def __init__(self, stem: str, directory: str):
        self.stem = stem
        self.directory = directory
        self.files: Dict[str, FileEntry] = {}     # suffix (lower) -> entry
        self.extras: List[FileEntry] = []
        self.output: Optional[orca_out.OrcaOutput] = None
        self.role: str = ROLE_OTHER
        self.role_evidence: str = ""
        self.parse_error: Optional[str] = None
        self.parent_stem: Optional[str] = None   # set for _atomNN fragments

    @property
    def is_calculation(self) -> bool:
        return any(s in self.files for s in _CALCULATION_SUFFIXES)

    @property
    def n_atoms(self) -> int:
        if self.output is not None and self.output.numbers is not None:
            return int(self.output.numbers.shape[0])
        return 0

    # -- accessors --------------------------------------------------------
    def get(self, *suffixes: str) -> Optional[str]:
        for s in suffixes:
            e = self.files.get(s.lower())
            if e:
                return e.path
        return None

    def has(self, *suffixes: str) -> bool:
        return self.get(*suffixes) is not None

    @property
    def out_path(self) -> Optional[str]:
        return self.get(".out", ".log")

    @property
    def gbw_path(self) -> Optional[str]:
        return self.get(".gbw")

    @property
    def wavefunction_path(self) -> Optional[str]:
        return self.get(".wfx", ".wfn", ".molden.input", ".mkl")

    def suffixes(self) -> List[str]:
        return sorted(self.files)

    def cubes(self) -> List[FileEntry]:
        return [e for e in self.files.values()
                if e.suffix.lower() in EXT_CUBE] + \
               [e for e in self.extras if e.suffix.lower() in EXT_CUBE]

    def parse(self, force: bool = False) -> Optional[orca_out.OrcaOutput]:
        if self.output is not None and not force:
            return self.output
        p = self.out_path
        if not p:
            return None
        try:
            self.output = orca_out.parse(p)
        except (OSError, ValueError) as exc:
            self.parse_error = str(exc)
            return None
        return self.output

    def label(self) -> str:
        bits = [self.stem]
        if self.role != ROLE_OTHER:
            bits.append("[%s]" % self.role)
        return " ".join(bits)

    def summary(self) -> Dict[str, object]:
        d: Dict[str, object] = {
            "stem": self.stem,
            "directory": self.directory,
            "role": self.role,
            "role_evidence": self.role_evidence,
            "files": {k: os.path.basename(v.path) for k, v in
                      sorted(self.files.items())},
            "n_files": len(self.files) + len(self.extras),
        }
        if self.output is not None:
            d["orca"] = self.output.summary()
        if self.parse_error:
            d["parse_error"] = self.parse_error
        return d


class Capability:
    """One visualisation, and whether this project can produce it."""

    def __init__(self, cid: str, label: str, category: str = ""):
        self.id = cid
        self.label = label
        self.category = category
        self.available = False
        self.needs_generation = False
        self.sources: List[str] = []
        self.missing: List[str] = []
        self.notes: List[str] = []

    def status(self) -> str:
        if self.available and not self.needs_generation:
            return "ready"
        if self.available and self.needs_generation:
            return "can be generated"
        return "unavailable"

    def explain(self) -> str:
        if self.available and not self.needs_generation:
            return "Ready. Source: " + ", ".join(
                os.path.basename(s) for s in self.sources[:3])
        if self.available:
            return "Can be generated. " + " ".join(self.notes)
        return "Missing: " + "; ".join(self.missing)

    def as_dict(self) -> Dict[str, object]:
        return {"id": self.id, "label": self.label, "category": self.category,
                "status": self.status(),
                "sources": [os.path.basename(s) for s in self.sources],
                "missing": list(self.missing), "notes": list(self.notes)}


class Project:
    """The result of scanning one calculation folder."""

    def __init__(self, root: str, name: str = ""):
        self.root = qpaths.normalize(root)
        self.name = name or os.path.basename(self.root.rstrip("\\/")) or "project"
        self.jobs: Dict[str, Job] = {}
        self.loose_cubes: List[FileEntry] = []
        self.multiwfn: Dict[str, str] = {}       # kind -> path
        self.geometry_files: List[FileEntry] = []
        self.data_files: List[FileEntry] = []
        self.capabilities: Dict[str, Capability] = {}
        self.messages: List[str] = []
        self.scan_errors: List[str] = []
        self.n_files_seen = 0

    # -- convenience ------------------------------------------------------
    def job_list(self, include_fragments: bool = False) -> List[Job]:
        jobs = [j for j in self.jobs.values()
                if include_fragments or j.role != ROLE_FRAGMENT]
        return sorted(jobs, key=lambda j: (j.role != ROLE_REFERENCE, j.stem))

    def reference_job(self) -> Optional[Job]:
        for j in self.job_list():
            if j.role == ROLE_REFERENCE:
                return j
        with_out = [j for j in self.job_list() if j.output is not None]
        if with_out:
            return max(with_out, key=lambda j: j.n_atoms)
        jl = self.job_list()
        return jl[0] if jl else None

    def job(self, stem: str) -> Optional[Job]:
        return self.jobs.get(stem)

    def by_role(self, role: str) -> List[Job]:
        return [j for j in self.job_list() if j.role == role]

    def tddft_jobs(self) -> List[Job]:
        return [j for j in self.job_list()
                if j.output is not None and j.output.excited_states]

    def all_cubes(self) -> List[FileEntry]:
        out = list(self.loose_cubes)
        for j in self.jobs.values():
            out.extend(j.cubes())
        seen: Set[str] = set()
        uniq = []
        for e in out:
            k = qpaths.key(e.path)
            if k not in seen:
                seen.add(k)
                uniq.append(e)
        return sorted(uniq, key=lambda e: e.name)

    def find_cubes(self, *keywords: str) -> List[FileEntry]:
        out = []
        for e in self.all_cubes():
            low = e.name.lower()
            if all(k.lower() in low for k in keywords):
                out.append(e)
        return out

    def molecule(self):
        """Best available geometry as a :class:`qcr.geometry.Molecule`."""
        from . import geometry
        ref = self.reference_job()
        if ref is not None:
            o = ref.parse()
            if o is not None and o.numbers is not None:
                mol = geometry.Molecule(o.numbers, o.coords,
                                        charge=o.charge,
                                        multiplicity=o.multiplicity,
                                        title=ref.stem, source=ref.out_path)
                mol.properties["level_of_theory"] = o.level_of_theory()
                return mol
            xyz = ref.get(".xyz")
            if xyz:
                return geometry.read_xyz(xyz)
        for e in self.geometry_files:
            if e.suffix.lower() == ".xyz":
                try:
                    return geometry.read_xyz(e.path)
                except (OSError, ValueError):
                    continue
        for e in self.all_cubes():
            try:
                cf = qcube.read_cube(e.path, allow_truncated=True)
                return geometry.Molecule(cf.numbers, cf.coords, title=self.name,
                                         source=e.path)
            except qcube.CubeError:
                continue
        return None

    def summary(self) -> Dict[str, object]:
        return {
            "name": self.name,
            "root": self.root,
            "n_files_seen": self.n_files_seen,
            "n_jobs": len(self.jobs),
            "jobs": [j.summary() for j in self.job_list()],
            "multiwfn_artifacts": {k: os.path.basename(v)
                                   for k, v in sorted(self.multiwfn.items())},
            "n_cubes": len(self.all_cubes()),
            "capabilities": [c.as_dict() for c in self.capability_list()],
            "messages": list(self.messages),
            "scan_errors": list(self.scan_errors),
        }

    def capability_list(self) -> List[Capability]:
        return [self.capabilities[k] for k in sorted(self.capabilities)]

    def available_capabilities(self) -> List[Capability]:
        return [c for c in self.capability_list() if c.available]

    def report(self) -> str:
        lines = ["Project: %s" % self.name, "Folder : %s" % self.root,
                 "%d file(s) scanned, %d job(s) identified."
                 % (self.n_files_seen, len(self.jobs)), ""]
        for j in self.job_list():
            o = j.parse()
            desc = j.stem
            if j.role != ROLE_OTHER:
                desc += "  [%s]" % j.role
            lines.append("  " + desc)
            if o is not None:
                lines.append("      %s, charge %s, mult %s, %s electrons"
                             % (o.level_of_theory(), o.charge, o.multiplicity,
                                o.n_electrons))
                if o.homo_index() is not None:
                    lines.append("      HOMO %d / LUMO %s, gap %s eV"
                                 % (o.homo_index(), o.lumo_index(),
                                    "%.3f" % o.gap_ev() if o.gap_ev() else "?"))
            lines.append("      files: " + ", ".join(j.suffixes()))
        lines.append("")
        lines.append("Visualisations:")
        for c in self.capability_list():
            lines.append("  [%-16s] %-34s %s"
                         % (c.status(), c.label, c.explain()))
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# Scanning
# ---------------------------------------------------------------------------
def scan(root: str, recursive: bool = True, max_files: int = 200000,
         parse_outputs: bool = True) -> Project:
    """Inventory a calculation folder.  Read-only."""
    project = Project(root)
    if not os.path.isdir(qpaths.extended(project.root)):
        project.scan_errors.append("Folder does not exist: %s" % project.root)
        return project

    files = qpaths.list_files(project.root, extensions=None,
                             recursive=recursive, max_files=max_files)
    project.n_files_seen = len(files)

    for path in files:
        entry = FileEntry(path)
        suf = entry.suffix.lower()
        name_low = entry.name.lower()

        # Multiwfn artifacts are recognised by name, not by extension.
        if name_low == "cpprop.txt":
            project.multiwfn["cpprop"] = path
            continue
        if name_low == "cdft.txt":
            project.multiwfn["cdft"] = path
            continue
        if name_low in ("paths.pdb", "paths.txt"):
            project.multiwfn["paths"] = path
            continue
        if name_low in ("func1.cub", "func2.cub"):
            project.multiwfn[name_low.split(".")[0]] = path
            project.loose_cubes.append(entry)
            continue

        if suf in EXT_CUBE:
            project.loose_cubes.append(entry)
        if suf in EXT_GEOMETRY:
            project.geometry_files.append(entry)
        if suf in EXT_DATA and suf not in (".txt",):
            project.data_files.append(entry)

        if suf in ALL_EXTENSIONS or suf in EXT_CUBE:
            stem = entry.stem
            # ORCA writes <job>.TDDFTGuess.gbw; fold it into the parent job.
            if name_low.endswith(".tddftguess.gbw"):
                stem = entry.name[: -len(".TDDFTGuess.gbw")]
            job = project.jobs.get(stem)
            if job is None:
                job = Job(stem, os.path.dirname(path))
                project.jobs[stem] = job
            if suf in job.files:
                job.extras.append(entry)
            else:
                job.files[suf] = entry

    # A shared basename only means a *job* if at least one calculation file is
    # present.  Everything else (loose cubes, CSV/JSON exports, wrapper logs)
    # is kept in the flat lists where it belongs.
    for stem in list(project.jobs):
        j = project.jobs[stem]
        if not j.is_calculation:
            for e in list(j.files.values()) + j.extras:
                if e.suffix.lower() in EXT_CUBE and e not in project.loose_cubes:
                    project.loose_cubes.append(e)
            del project.jobs[stem]
            continue
        # Discard .out/.log files that are not ORCA output at all.
        for suf in (".out", ".log"):
            e = j.files.get(suf)
            if e is not None and not is_orca_output(e.path):
                del j.files[suf]
                project.data_files.append(e)
        if not j.is_calculation:
            del project.jobs[stem]

    if parse_outputs:
        for j in project.jobs.values():
            j.parse()

    # ORCA's per-element Hirshfeld reference jobs are tagged and attached to
    # their parent so they never compete to be "the" calculation.
    for stem, j in project.jobs.items():
        m = _FRAGMENT_STEM.match(stem)
        if m and m.group("parent") in project.jobs:
            j.role = ROLE_FRAGMENT
            j.parent_stem = m.group("parent")
            j.role_evidence = ("auxiliary single-atom reference job written by "
                               "ORCA for '%s'" % j.parent_stem)

    assign_roles(project)
    build_capabilities(project)
    return project


_HINT_PLUS = re.compile(r"(?:^|[_\-.])(np1|n\+1|anion|minus1e|plus1e|red|"
                        r"reduced|nplus)(?:$|[_\-.])", re.I)
_HINT_MINUS = re.compile(r"(?:^|[_\-.])(nm1|n-1|cation|ox|oxidised|oxidized|"
                         r"nminus)(?:$|[_\-.])", re.I)
_HINT_REF = re.compile(r"(?:^|[_\-.])(sp|singlepoint|neutral|ref|gs|ground|"
                       r"opt|fukui_n)(?:$|[_\-.])", re.I)


def assign_roles(project: Project) -> None:
    """Decide which job is N, N+1 and N-1, from electron counts first."""
    jobs = [j for j in project.jobs.values()
            if j.output is not None and j.role != ROLE_FRAGMENT]
    if not jobs:
        for j in project.jobs.values():
            if j.role != ROLE_FRAGMENT:
                j.role = ROLE_OTHER
        return

    for j in jobs:
        if j.output.excited_states:
            j.role = ROLE_TDDFT
            j.role_evidence = "%d excited states in the output" % len(
                j.output.excited_states)

    # Reference = the most common (charge, n_electrons) among non-TDDFT jobs.
    # Ties are broken by molecule size first: a folder always contains more
    # single-atom auxiliary jobs than real ones, so counting alone would pick
    # a lone atom as "the molecule".
    counts: Dict[Tuple[Optional[int], Optional[int]], List[Job]] = {}
    for j in jobs:
        counts.setdefault((j.output.charge, j.output.n_electrons), []).append(j)

    def score(group: List[Job]) -> Tuple[int, int, int]:
        n_atoms = max((j.n_atoms for j in group), default=0)
        hinted = sum(1 for j in group if _HINT_REF.search(j.stem))
        return (n_atoms, len(group), hinted)

    if not counts:
        return
    ref_key = max(counts, key=lambda k: score(counts[k]))
    ref_charge, ref_nel = ref_key
    ref_natoms = max((j.n_atoms for j in counts[ref_key]), default=0)
    for j in counts[ref_key]:
        if j.role != ROLE_TDDFT and j.n_atoms == ref_natoms:
            j.role = ROLE_REFERENCE
            j.role_evidence = "%d atoms, charge %s, %s electrons (reference)" % (
                ref_natoms, ref_charge, ref_nel)

    if ref_nel is None:
        return
    for j in jobs:
        if j.role in (ROLE_REFERENCE, ROLE_TDDFT):
            continue
        nel = j.output.n_electrons
        q = j.output.charge
        if ref_natoms and j.n_atoms and j.n_atoms != ref_natoms:
            j.role = ROLE_OTHER
            j.role_evidence = ("%d atoms against %d for the reference -- a "
                               "different system" % (j.n_atoms, ref_natoms))
            continue
        if nel == ref_nel + 1 and (ref_charge is None or q == ref_charge - 1):
            j.role = ROLE_PLUS
            j.role_evidence = "one more electron (%d) and charge %s" % (nel, q)
        elif nel == ref_nel - 1 and (ref_charge is None or q == ref_charge + 1):
            j.role = ROLE_MINUS
            j.role_evidence = "one fewer electron (%d) and charge %s" % (nel, q)
        else:
            j.role = ROLE_OTHER
            if _HINT_PLUS.search(j.stem):
                j.role_evidence = ("filename suggests N+1 but the output "
                                   "reports %s electrons against %s for the "
                                   "reference" % (nel, ref_nel))
            elif _HINT_MINUS.search(j.stem):
                j.role_evidence = ("filename suggests N-1 but the output "
                                   "reports %s electrons against %s for the "
                                   "reference" % (nel, ref_nel))

    # Prefer TD-DFT jobs to also count as reference geometry providers.
    if not project.by_role(ROLE_REFERENCE):
        for j in jobs:
            if j.role == ROLE_TDDFT:
                j.role = ROLE_REFERENCE
                break


# ---------------------------------------------------------------------------
# Capability analysis
# ---------------------------------------------------------------------------
_CUBE_HINTS = {
    "homo": ("homo",),
    "lumo": ("lumo",),
    "density": ("density", "eldens", "rho"),
    "esp": ("esp", "vpot", "mep", "potential"),
    "spin": ("spin",),
}


def build_capabilities(project: Project) -> None:
    """Work out which figures this project supports and why."""
    caps: Dict[str, Capability] = {}

    def add(cid: str, label: str, category: str) -> Capability:
        c = Capability(cid, label, category)
        caps[cid] = c
        return c

    ref = project.reference_job()
    cubes = project.all_cubes()
    cube_names = {e.name.lower(): e.path for e in cubes}

    def cube_matching(*keys: str) -> Optional[str]:
        for name, path in sorted(cube_names.items()):
            if all(k in name for k in keys):
                return path
        return None

    have_gbw = any(j.gbw_path for j in project.job_list())
    have_out = ref is not None and ref.output is not None

    # -- structure --------------------------------------------------------
    c = add("structure", "Molecular structure", "Structure")
    mol_src = None
    if ref is not None and ref.output is not None and ref.output.numbers is not None:
        mol_src = ref.out_path
    elif project.geometry_files:
        mol_src = project.geometry_files[0].path
    elif cubes:
        mol_src = cubes[0].path
    if mol_src:
        c.available = True
        c.sources = [mol_src]
        if have_out and ref.output.mayer_bond_orders:
            c.notes.append("Mayer bond orders available for bond-order styling.")
    else:
        c.missing.append("any file containing a geometry (.out, .xyz or .cube)")

    # -- orbitals ---------------------------------------------------------
    for cid, label, hints in (("homo", "HOMO", ("homo",)),
                              ("lumo", "LUMO", ("lumo",))):
        c = add(cid, "%s isosurface" % label, "Orbitals")
        p = cube_matching(*hints)
        if p:
            c.available = True
            c.sources = [p]
        elif have_gbw and have_out and ref.output.homo_index() is not None:
            c.available = True
            c.needs_generation = True
            idx = (ref.output.homo_index() if cid == "homo"
                   else ref.output.lumo_index())
            c.sources = [j.gbw_path for j in project.job_list() if j.gbw_path][:1]
            c.notes.append("orca_plot will generate MO %s from the .gbw." % idx)
        else:
            if not have_gbw:
                c.missing.append("a %s cube, or a .gbw plus a configured ORCA "
                                 "installation" % label)
            else:
                c.missing.append("orbital indices (the .out file is missing or "
                                 "has no ORBITAL ENERGIES section)")

    c = add("orbital_any", "Arbitrary molecular orbital", "Orbitals")
    if have_gbw and have_out:
        c.available = True
        c.needs_generation = True
        c.sources = [j.gbw_path for j in project.job_list() if j.gbw_path][:1]
        c.notes.append("Any occupied or virtual MO can be generated on demand.")
    elif [e for e in cubes if "mo" in e.name.lower()]:
        c.available = True
        c.sources = [e.path for e in cubes if "mo" in e.name.lower()][:3]
    else:
        c.missing.append("a .gbw file plus a configured ORCA installation")

    # -- densities --------------------------------------------------------
    c = add("density", "Electron density", "Densities")
    p = cube_matching("density") or cube_matching("eldens")
    if p:
        c.available = True
        c.sources = [p]
    elif have_gbw:
        c.available = True
        c.needs_generation = True
        c.sources = [j.gbw_path for j in project.job_list() if j.gbw_path][:1]
        c.notes.append("orca_plot can plot the SCF electron density.")
    else:
        c.missing.append("a density cube or a .gbw file")

    c = add("spin_density", "Spin density", "Densities")
    p = cube_matching("spin")
    unrestricted = have_out and ref.output.unrestricted
    if p:
        c.available = True
        c.sources = [p]
    elif have_gbw and any(j.output is not None and j.output.unrestricted
                          for j in project.job_list()):
        open_shell = [j for j in project.job_list()
                      if j.gbw_path and j.output is not None
                      and j.output.unrestricted]
        c.available = True
        c.needs_generation = True
        c.sources = [j.gbw_path for j in open_shell][:1]
        c.notes.append("Open-shell job(s) available: %s."
                       % ", ".join(j.stem for j in open_shell[:3]))
    else:
        c.missing.append("an unrestricted (open-shell) calculation; the "
                         "reference job is closed-shell, so the spin density "
                         "is identically zero")

    # -- ESP --------------------------------------------------------------
    c = add("esp", "MEP / ESP mapped surface", "Densities")
    esp = cube_matching("esp") or cube_matching("vpot") or cube_matching("mep")
    dens = cube_matching("density") or cube_matching("eldens")
    if esp and dens:
        c.available = True
        c.sources = [dens, esp]
        c.notes.append("Density isosurface coloured by the ESP cube.")
    elif esp and not dens:
        c.missing.append("an electron-density cube to build the surface from "
                         "(an ESP cube alone gives only an ESP isosurface, "
                         "which is a different quantity)")
    elif dens and not esp:
        c.missing.append("an ESP/Vpot cube")
    else:
        c.missing.append("an electron-density cube and an ESP cube")

    # -- charges ----------------------------------------------------------
    c = add("charges", "Atomic charges", "Charges")
    schemes: Dict[str, List[str]] = {}
    for j in project.job_list():
        if j.output is None:
            continue
        for s in j.output.available_charge_schemes():
            schemes.setdefault(s, []).append(j.stem)
    if schemes:
        c.available = True
        c.sources = [j.out_path for j in project.job_list()
                     if j.output is not None and j.output.charges][:1]
        c.notes.append("Schemes found: " + ", ".join(sorted(schemes)) + ".")
    else:
        c.missing.append("a population analysis in the ORCA output "
                         "(Mulliken/Loewdin/Hirshfeld/CHELPG)")

    # -- Fukui ------------------------------------------------------------
    n_job = next(iter(project.by_role(ROLE_REFERENCE)), None)
    p_job = next(iter(project.by_role(ROLE_PLUS)), None)
    m_job = next(iter(project.by_role(ROLE_MINUS)), None)

    c = add("fukui_condensed", "Condensed Fukui / dual descriptor", "Fukui")
    if "cdft" in project.multiwfn:
        c.available = True
        c.sources = [project.multiwfn["cdft"]]
        c.notes.append("Read directly from Multiwfn's CDFT.txt.")
    elif n_job and p_job and m_job and all(
            j.output is not None and j.output.charges for j in (n_job, p_job, m_job)):
        c.available = True
        c.needs_generation = True
        c.sources = [j.out_path for j in (n_job, p_job, m_job)]
        c.notes.append("Computed from the atomic charges of the three species.")
    else:
        miss = []
        if not p_job:
            miss.append("an N+1 (one extra electron) calculation")
        if not m_job:
            miss.append("an N-1 (one fewer electron) calculation")
        c.missing.append(" and ".join(miss) if miss
                         else "atomic charges in all three outputs")

    c = add("fukui_volumetric", "Fukui functions f+/f-/Δf (3-D)", "Fukui")
    dens_by_role: Dict[str, str] = {}
    for role, job in ((ROLE_REFERENCE, n_job), (ROLE_PLUS, p_job),
                      (ROLE_MINUS, m_job)):
        if job is None:
            continue
        for e in job.cubes():
            if any(h in e.name.lower() for h in ("density", "eldens", "rho")):
                dens_by_role[role] = e.path
                break
    if len(dens_by_role) == 3:
        c.available = True
        c.sources = list(dens_by_role.values())
    elif n_job and p_job and m_job and all(j.gbw_path for j in (n_job, p_job, m_job)):
        c.available = True
        c.needs_generation = True
        c.sources = [j.gbw_path for j in (n_job, p_job, m_job)]
        c.notes.append("Three density cubes will be generated on a common grid.")
    else:
        have = ", ".join(sorted(dens_by_role)) or "none"
        c.missing.append("density cubes (or .gbw files) for all of N, N+1 and "
                         "N-1; currently have: %s" % have)

    # -- TD-DFT -----------------------------------------------------------
    td = project.tddft_jobs()
    c = add("tddft_spectrum", "UV/Vis spectrum", "Excited states")
    stk = [e for e in project.data_files if e.name.lower().endswith(".stk")]
    if td:
        c.available = True
        c.sources = [j.out_path for j in td]
        c.notes.append("%d excited state(s) parsed from the ORCA output."
                       % len(td[0].output.excited_states))
    elif stk:
        c.available = True
        c.sources = [e.path for e in stk]
        c.notes.append("Stick spectrum from orca_mapspc output.")
    else:
        c.missing.append("a TD-DFT calculation with an absorption spectrum")

    c = add("tddft_densities", "Excited-state densities / NTOs", "Excited states")
    cis_jobs = [j for j in project.job_list() if j.has(".cis") and j.gbw_path]
    nto_cubes = [e for e in cubes if "nto" in e.name.lower()]
    if nto_cubes:
        c.available = True
        c.sources = [e.path for e in nto_cubes][:4]
    elif cis_jobs:
        c.available = True
        c.needs_generation = True
        c.sources = [j.gbw_path for j in cis_jobs][:1]
        c.notes.append("orca_plot can produce CIS/TD-DFT difference and "
                       "transition densities from the .cis file.")
    else:
        c.missing.append("a .cis file beside the TD-DFT .gbw, or ready-made "
                         "NTO/difference-density cubes")

    # -- QTAIM ------------------------------------------------------------
    c = add("qtaim", "QTAIM critical points and bond paths", "Topology")
    if "cpprop" in project.multiwfn:
        c.available = True
        c.sources = [project.multiwfn["cpprop"]]
        if "paths" in project.multiwfn:
            c.notes.append("Traced bond paths available.")
        else:
            c.notes.append("No traced paths exported; bond-path proxies through "
                           "each BCP can be drawn instead (clearly labelled).")
    else:
        wfn = None
        for j in project.job_list():
            wfn = wfn or j.get(".wfx", ".wfn")
        if wfn:
            c.available = True
            c.needs_generation = True
            c.sources = [wfn]
            c.notes.append("Multiwfn will run the topology analysis.")
        elif have_gbw:
            c.available = True
            c.needs_generation = True
            c.sources = [j.gbw_path for j in project.job_list() if j.gbw_path][:1]
            c.notes.append("orca_2aim will produce a .wfn, then Multiwfn runs "
                           "the topology analysis.")
        else:
            c.missing.append("CPprop.txt, a .wfn/.wfx file, or a .gbw plus "
                             "configured ORCA and Multiwfn installations")

    # -- NCI --------------------------------------------------------------
    c = add("nci", "NCI / RDG surfaces", "Topology")
    rdg = cube_matching("rdg") or project.multiwfn.get("func2")
    sgn = (cube_matching("sign") or cube_matching("lambda2")
           or project.multiwfn.get("func1"))
    if rdg and sgn:
        c.available = True
        c.sources = [rdg, sgn]
    else:
        wfn = None
        for j in project.job_list():
            wfn = wfn or j.get(".wfx", ".wfn", ".molden.input")
        if wfn:
            c.available = True
            c.needs_generation = True
            c.sources = [wfn]
            c.notes.append("Multiwfn will run the NCI analysis (menu 20 -> 1).")
        else:
            c.missing.append("RDG and sign(λ₂)ρ cubes, or a wavefunction file "
                             "plus a configured Multiwfn installation")

    project.capabilities = caps


def describe_cube(path: str) -> Dict[str, object]:
    """Header-only description used by the file browser in the UI."""
    try:
        h = qcube.read_cube_header(path)
    except (OSError, qcube.CubeError) as exc:
        return {"path": path, "error": str(exc)}
    h["path"] = path
    h["name"] = os.path.basename(path)
    try:
        h["size"] = os.path.getsize(qpaths.extended(path))
    except OSError:
        h["size"] = 0
    return h
