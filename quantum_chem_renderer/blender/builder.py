"""Per-property pipelines: load/derive data off-thread, build the scene on the
main thread.

Each property has a ``prepare_*`` function (worker thread: parsing, numpy,
subprocesses -- no ``bpy``) and a ``build_*`` function (main thread: creates
Blender data from the prepared payload).  Keeping them separated in one file
makes the data dependencies of every figure explicit and reviewable.
"""

from __future__ import annotations

import os
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from ..qcr import colormaps, cube as qcube, discovery, elements
from ..qcr import fukui as qfukui
from ..qcr import geometry, grids as qgrids
from ..qcr import multiwfn_out as mw
from ..qcr import nci as qnci
from ..qcr import paths as qpaths
from ..qcr import spectra as qspectra
from ..qcr import tools as qtools
from ..qcr.cube import Grid
from . import state


class BuildError(Exception):
    """A problem the user can act on; the message is shown verbatim."""


# ---------------------------------------------------------------------------
# Shared helpers (worker thread)
# ---------------------------------------------------------------------------
def load_cube(path: str, max_points: Optional[int] = None,
              progress=None) -> qcube.CubeFile:
    if progress is not None:
        progress.report(None, "reading %s" % os.path.basename(path))
    return state.get_cube(
        path, lambda p: qcube.read_cube(p, max_values=max_points))


def molecule_from_project(project: "discovery.Project", job_stem: str = ""
                          ) -> geometry.Molecule:
    job = project.job(job_stem) if job_stem else None
    if job is None or job.output is None or job.output.numbers is None:
        mol = project.molecule()
        if mol is None:
            raise BuildError(
                "No geometry could be found in this project. At least one "
                ".out, .xyz or .cube file is needed.")
        return mol
    o = job.output
    mol = geometry.Molecule(o.numbers, o.coords, charge=o.charge,
                            multiplicity=o.multiplicity, title=job.stem,
                            source=job.out_path)
    mol.properties["level_of_theory"] = o.level_of_theory()
    mol.properties["mayer_bond_orders"] = dict(o.mayer_bond_orders)
    mol.properties["homo_index"] = o.homo_index()
    mol.properties["lumo_index"] = o.lumo_index()
    if o.gap_ev() is not None:
        mol.properties["gap_ev"] = o.gap_ev()
    return mol


def oriented(mol: geometry.Molecule, settings) -> Tuple[geometry.Molecule,
                                                        Dict[str, Any]]:
    """Apply the chosen orientation and report the matrix used."""
    mode = settings.orientation
    if mode == "LOCKED":
        R = np.array(settings.locked_matrix, dtype=np.float64).reshape(3, 3)
    elif mode == "NONE":
        R = np.eye(3)
    else:
        R = geometry.orientation_matrix(
            mol, "plane" if mode == "PLANE" else "principal",
            mass_weighted=settings.mass_weighted)
    out = geometry.apply_orientation(mol, R)
    return out, {"mode": mode, "matrix": [[float(v) for v in row] for row in R],
                 "center": out.properties.get("orientation_center")}


def transform_points(points: np.ndarray, mol_meta: Dict[str, Any]) -> np.ndarray:
    """Apply the same orientation to grid-derived points as to the molecule."""
    R = np.array(mol_meta["matrix"], dtype=np.float64)
    c = np.array(mol_meta.get("center") or [0.0, 0.0, 0.0], dtype=np.float64)
    return (np.asarray(points, dtype=np.float64) - c) @ R.T


def orient_grid(grid: Grid, mol_meta: Dict[str, Any]) -> Grid:
    """Rotate a grid's frame so it stays registered with the oriented molecule.

    The voxel *values* are untouched; only the origin and axis vectors move,
    which is exact -- no interpolation and therefore no smoothing of the field.
    """
    R = np.array(mol_meta["matrix"], dtype=np.float64)
    c = np.array(mol_meta.get("center") or [0.0, 0.0, 0.0], dtype=np.float64)
    if np.allclose(R, np.eye(3)) and np.allclose(c, 0):
        return grid
    new_origin = (grid.origin - c) @ R.T
    new_axes = grid.axes @ R.T
    return Grid(new_origin, new_axes, grid.data)


def resolve_orbital_index(props, job) -> Tuple[int, int, str]:
    """Turn the UI's orbital selection into (index, operator, description)."""
    o = job.output if job is not None else None
    spin = "beta" if props.orbital_spin == "BETA" else "alpha"
    operator = 1 if (props.orbital_spin == "BETA" and o is not None
                     and o.unrestricted) else 0
    if props.orbital_relative == "ABSOLUTE":
        idx = int(props.orbital_index)
        return idx, operator, "MO %d" % idx
    if o is None:
        raise BuildError(
            "HOMO/LUMO-relative selection needs the ORCA output file so the "
            "frontier orbitals can be identified from the occupations.")
    base = o.homo_index(spin) if props.orbital_relative == "HOMO" \
        else o.lumo_index(spin)
    if base is None:
        raise BuildError(
            "The %s could not be determined from '%s'. The ORBITAL ENERGIES "
            "section is missing or has no occupied orbitals."
            % (props.orbital_relative, os.path.basename(job.out_path or "?")))
    idx = int(base) + int(props.orbital_offset)
    name = props.orbital_relative
    if props.orbital_offset > 0:
        name += "+%d" % props.orbital_offset
    elif props.orbital_offset < 0:
        name += "%d" % props.orbital_offset
    return idx, operator, name


def orbital_caption(job, index: int, spin: str) -> str:
    if job is None or job.output is None:
        return "MO %d" % index
    orb = job.output.orbital(index, "beta" if spin == "BETA" else "alpha")
    if orb is None:
        return "MO %d" % index
    occ = "occupied" if orb.occupation > 1e-6 else "virtual"
    return "MO %d (%s, %.3f eV, occ %.2f)" % (index, occ, orb.energy_ev,
                                              orb.occupation)


# ---------------------------------------------------------------------------
# Cube acquisition (may run external tools)
# ---------------------------------------------------------------------------
def obtain_cube(kind: str, project, job, prefs, cache, progress, cancel,
                orbital: Optional[int] = None, operator: int = 0,
                manifest=None, provenance: Optional[Dict[str, Any]] = None
                ) -> str:
    """Return a path to the requested cube, generating it if necessary.

    ``kind`` is one of ``mo``, ``density``, ``spin_density``.
    """
    hints = {"mo": ("mo%d" % orbital,) if orbital is not None else ("mo",),
             "density": ("density",), "spin_density": ("spin",)}[kind]
    for e in project.all_cubes():
        low = e.name.lower()
        if all(h in low for h in hints):
            return e.path
    if kind == "mo" and orbital is not None and job is not None:
        # HOMO/LUMO cubes are often named by role rather than by index.
        o = job.output
        if o is not None:
            role = None
            if o.homo_index() == orbital:
                role = "homo"
            elif o.lumo_index() == orbital:
                role = "lumo"
            if role:
                for e in project.all_cubes():
                    if role in e.name.lower():
                        return e.path

    gbw, source_job = _select_gbw(kind, project, job)
    if provenance is not None:
        provenance["gbw"] = gbw
        provenance["job"] = source_job.stem if source_job is not None else ""
        provenance["rerouted"] = bool(
            source_job is not None and job is not None and source_job is not job)

    exe = prefs.resolve("orca_plot")
    ok, why = qtools.validate_executable(exe)
    if not ok:
        raise BuildError(
            "orca_plot is required to generate this cube but is not usable "
            "(%s). Set the ORCA folder in the add-on preferences." % why)

    ngrid = int(prefs.default_grid_points)
    settings = {"kind": kind, "orbital": orbital, "operator": operator,
                "ngrid": ngrid}
    key, entry = cache.lookup("cube", [gbw], settings)
    if entry is not None:
        progress.log("Reusing cached cube %s" % os.path.basename(entry.path))
        return entry.path

    cancel.check()
    progress.report(None, "running orca_plot (%s)" % kind)
    plot = qtools.OrcaPlot(exe, _orca_version_tuple(prefs),
                           timeout=prefs.timeout_seconds())
    workdir = cache.workdir("orca_plot")
    produced, run = plot.generate(gbw, workdir, plot_type=kind, orbital=orbital,
                                  operator=operator, ngrid=ngrid,
                                  cancel=cancel,
                                  on_line=lambda l: progress.report(None, l[:60])
                                  if "%" in l else None)
    if manifest is not None:
        manifest.add_command(run, purpose="generate %s cube" % kind)
    label = "%s_%s" % (job.stem if job else "job", kind if orbital is None
                       else "mo%d" % orbital)
    entry = cache.adopt("cube", produced, [gbw], settings,
                        meta={"kind": kind, "orbital": orbital,
                              "ngrid": ngrid, "command": run.command_line()},
                        label=label)
    progress.log("Generated %s" % os.path.basename(entry.path))
    return entry.path


def _select_gbw(kind: str, project, job) -> Tuple[str, Any]:
    """Choose the wavefunction a cube should be generated from.

    A spin density only exists for an unrestricted reference, so it must come
    from an open-shell job even when the user is looking at the closed-shell
    one.  Silently using the selected job here is what previously sent
    ``orca_plot`` a request it could not satisfy.
    """
    if kind == "spin_density":
        candidates = [j for j in project.job_list()
                      if j.gbw_path and j.output is not None
                      and j.output.unrestricted]
        if job is not None and job in candidates:
            return job.gbw_path, job
        if candidates:
            return candidates[0].gbw_path, candidates[0]
        closed = job.stem if job is not None else "the selected job"
        raise BuildError(
            "Spin density needs an unrestricted (open-shell) calculation, and "
            "this project has none with a .gbw file.\n"
            "'%s' is closed-shell, so its spin density is identically zero.\n"
            "Run the calculation with UKS (or on a species with unpaired "
            "electrons) and rescan." % closed)

    if job is not None and job.gbw_path:
        return job.gbw_path, job
    for j in project.job_list():
        if j.gbw_path:
            return j.gbw_path, j
    raise BuildError(
        "No suitable cube file was found and no .gbw file is available to "
        "generate one from.")


def _orca_version_tuple(prefs) -> Optional[Tuple[int, int, int]]:
    v = (prefs.orca_version or "").split(".")
    try:
        nums = [int(x) for x in v if x.isdigit()]
        if nums:
            while len(nums) < 3:
                nums.append(0)
            return (nums[0], nums[1], nums[2])
    except ValueError:
        pass
    return None


# ---------------------------------------------------------------------------
# prepare_* : worker thread
# ---------------------------------------------------------------------------
def prepare_structure(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    mol = molecule_from_project(project, ctxdata["job_stem"])
    mol, orient = oriented(mol, ctxdata["structure"])
    progress.report(0.6, "perceiving bonds")
    bonds = _perceive(mol, ctxdata["structure"])
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "caption": mol.properties.get("level_of_theory", "")}


def _perceive(mol: geometry.Molecule, s) -> List[geometry.Bond]:
    bs = geometry.BondSettings()
    bs.tolerance = s.tolerance
    bs.metal_tolerance = s.metal_tolerance
    bs.hydrogen_tolerance = s.hydrogen_tolerance
    bs.metal_needs_donor = s.metal_needs_donor
    bs.max_metal_coordination = s.max_metal_coordination
    bs.mayer_threshold = s.mayer_threshold
    bs.use_mayer = s.use_mayer
    mayer = mol.properties.get("mayer_bond_orders") if s.use_mayer else None
    bonds = geometry.perceive_bonds(mol, bs, mayer or None)
    if s.bond_edits:
        bonds = geometry.apply_bond_edits(mol, bonds, s.bond_edits)
    return bonds


def prepare_scalar_field(ctxdata, progress, cancel) -> Dict[str, Any]:
    """Orbital / density / spin-density: one signed field, two lobes."""
    project = ctxdata["project"]
    props = ctxdata["props"]
    job = project.job(ctxdata["job_stem"])
    kind = {"ORBITAL": "mo", "DENSITY": "density",
            "SPIN_DENSITY": "spin_density"}[ctxdata["property_type"]]

    orbital = operator = None
    caption = ""
    if kind == "mo":
        idx, operator, name = resolve_orbital_index(props, job)
        orbital = idx
        caption = orbital_caption(job, idx, props.orbital_spin)

    progress.report(0.1, "locating cube")
    cube_provenance: Dict[str, Any] = {}
    if ctxdata["use_manual_cube"] and ctxdata["manual_cube"] not in ("", "NONE"):
        path = ctxdata["manual_cube"]
    else:
        path = obtain_cube(kind, project, job, ctxdata["prefs"],
                           ctxdata["cache"], progress, cancel,
                           orbital=orbital, operator=operator or 0,
                           manifest=ctxdata.get("manifest"),
                           provenance=cube_provenance)
    # A spin density can only come from an open-shell job, which may not be the
    # one selected in the panel.  Say so in the figure rather than letting a
    # reader assume it belongs to the selected calculation.
    if cube_provenance.get("rerouted") and cube_provenance.get("job"):
        src = project.job(cube_provenance["job"])
        detail = cube_provenance["job"]
        if src is not None and src.output is not None:
            detail += " (charge %s, multiplicity %s)" % (
                src.output.charge, src.output.multiplicity)
        note = "from " + detail
        caption = note if not caption else (caption + "   |   " + note)
    cancel.check()
    progress.report(0.35, "reading cube")
    cf = load_cube(path, ctxdata["max_points"], progress)

    mol = molecule_from_project(project, ctxdata["job_stem"])
    if mol.natoms != cf.natoms:
        mol = geometry.Molecule(cf.numbers, cf.coords, title=project.name,
                                source=path)
    mol, orient = oriented(mol, ctxdata["structure"])
    grid = orient_grid(cf.grid, orient)
    progress.report(0.6, "perceiving bonds")
    bonds = _perceive(mol, ctxdata["structure"])

    stats = cf.grid.stats()
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "grid": grid, "cube_path": path, "stats": stats,
            "caption": caption, "orbital": orbital, "operator": operator,
            "field_kind": kind, "cube_provenance": cube_provenance}


def prepare_esp(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    cap = project.capabilities.get("esp")
    if cap is None or not cap.available:
        raise BuildError(
            "ESP mapping is unavailable. " + (cap.explain() if cap else ""))
    dens_path, esp_path = cap.sources[0], cap.sources[1]

    progress.report(0.15, "reading density cube")
    dens = load_cube(dens_path, ctxdata["max_points"], progress)
    cancel.check()
    progress.report(0.45, "reading ESP cube")
    esp = load_cube(esp_path, ctxdata["max_points"], progress)

    comp = qgrids.check_grids(dens.grid, esp.grid)
    resample_record = None
    esp_grid = esp.grid
    if not comp.identical_lattice:
        if not comp.ok:
            raise BuildError(
                "The density and ESP cubes are not compatible:\n  "
                + "\n  ".join(comp.blocking))
        progress.report(0.6, "resampling ESP onto the density grid")
        esp_grid, resample_record = qgrids.resample_onto(esp.grid, dens.grid)

    mol = geometry.Molecule(dens.numbers, dens.coords, title=project.name,
                            source=dens_path)
    ref = molecule_from_project(project, ctxdata["job_stem"])
    if ref.natoms == mol.natoms:
        mol.properties.update(ref.properties)
    mol, orient = oriented(mol, ctxdata["structure"])
    bonds = _perceive(mol, ctxdata["structure"])

    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "density": orient_grid(dens.grid, orient),
            "esp": orient_grid(esp_grid, orient),
            "density_path": dens_path, "esp_path": esp_path,
            "grid_check": comp.as_dict(), "resampling": resample_record,
            "esp_stats": esp_grid.stats()}


def prepare_charges(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    s = ctxdata["charges"]
    scheme = s.scheme
    if scheme in ("", "NONE"):
        raise BuildError("No atomic-charge scheme is available in this project.")

    values, source, label = _charge_array(project, ctxdata["job_stem"], scheme)
    diff_label = ""
    if s.difference_mode and s.difference_job not in ("", "NONE"):
        other, other_src, _ = _charge_array(project, s.difference_job, scheme)
        if other.shape != values.shape:
            raise BuildError(
                "The two jobs have different atom counts (%d vs %d); charges "
                "cannot be subtracted." % (values.size, other.size))
        values = values - other
        diff_label = " difference vs %s" % s.difference_job
        source = "%s minus %s" % (os.path.basename(source),
                                  os.path.basename(other_src))

    mol = molecule_from_project(project, ctxdata["job_stem"])
    if mol.natoms != values.size:
        raise BuildError(
            "The charge table has %d entries but the geometry has %d atoms."
            % (values.size, mol.natoms))
    mol, orient = oriented(mol, ctxdata["structure"])
    bonds = _perceive(mol, ctxdata["structure"])
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "values": values, "scheme": scheme, "scheme_label": label + diff_label,
            "source": source, "is_difference": bool(s.difference_mode)}


def _charge_array(project, job_stem: str, scheme: str
                  ) -> Tuple[np.ndarray, str, str]:
    pretty = {"mulliken": "Mulliken", "loewdin": "Löwdin",
              "hirshfeld": "Hirshfeld", "chelpg": "CHELPG", "mbis": "MBIS",
              "hirshfeld_cdft": "Hirshfeld (Multiwfn)"}
    if scheme == "hirshfeld_cdft":
        path = project.multiwfn.get("cdft")
        if not path:
            raise BuildError("CDFT.txt is not present in this project.")
        res = mw.parse_cdft(path)
        arr = res.get("q_n")
        if arr is None:
            raise BuildError("CDFT.txt has no q(N) column.")
        return arr, path, pretty[scheme]
    job = project.job(job_stem)
    if job is None or job.output is None or scheme not in job.output.charges:
        for j in project.job_list():
            if j.output is not None and scheme in j.output.charges:
                job = j
                break
    if job is None or job.output is None or scheme not in job.output.charges:
        raise BuildError(
            "No '%s' charges found in the selected job's output." % scheme)
    return job.output.charges[scheme], job.out_path, pretty.get(scheme,
                                                                scheme.title())


def prepare_fukui(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    s = ctxdata["fukui"]
    if s.mode == "CONDENSED":
        return _prepare_fukui_condensed(ctxdata, progress, cancel)
    return _prepare_fukui_volumetric(ctxdata, progress, cancel)


def _prepare_fukui_condensed(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    s = ctxdata["fukui"]
    kind = s.kind
    cdft_path = project.multiwfn.get("cdft")
    validation: Dict[str, Any] = {}

    if cdft_path:
        res = mw.parse_cdft(cdft_path)
        values = res.get(kind)
        if values is None:
            raise BuildError(
                "CDFT.txt does not contain the '%s' column. Available: %s"
                % (kind, ", ".join(res.available())))
        source = cdft_path
        scheme_label = "%s partition (Multiwfn CDFT)" % res.partition
        extra = {"globals": res.globals}
    else:
        jobs = {}
        for role, prop in ((discovery.ROLE_REFERENCE, s.job_n),
                           (discovery.ROLE_PLUS, s.job_np1),
                           (discovery.ROLE_MINUS, s.job_nm1)):
            j = project.job(prop) if prop not in ("", "NONE") else None
            if j is None:
                found = project.by_role(role)
                j = found[0] if found else None
            jobs[role] = j
        missing = [k for k, v in jobs.items() if v is None]
        if missing:
            raise BuildError(
                "Condensed Fukui needs all three species; missing: %s. "
                "Assign them in the Fukui panel." % ", ".join(missing))
        outs = {k: v.output for k, v in jobs.items()}
        if s.strict_validation:
            v = qfukui.validate(n_out=outs[discovery.ROLE_REFERENCE],
                                np1_out=outs[discovery.ROLE_PLUS],
                                nm1_out=outs[discovery.ROLE_MINUS])
            validation = v.as_dict()
            if not v.ok:
                raise BuildError(
                    "These calculations are not a valid N-1/N/N+1 set:\n  "
                    + "\n  ".join(v.blocking)
                    + "\n\nTurn off strict validation to override.")
            for w in v.warnings:
                progress.log(w, "WARNING")
        scheme = "hirshfeld"
        for cand in ("hirshfeld", "loewdin", "mulliken", "chelpg"):
            if all(cand in o.charges for o in outs.values() if o is not None):
                scheme = cand
                break
        cond = qfukui.condensed_from_charges(
            outs[discovery.ROLE_REFERENCE].charges[scheme],
            outs[discovery.ROLE_PLUS].charges[scheme],
            outs[discovery.ROLE_MINUS].charges[scheme], scheme=scheme)
        values = cond.get(kind)
        if values is None:
            raise BuildError("Could not compute '%s' from the charges." % kind)
        source = "; ".join(os.path.basename(j.out_path or "") for j in jobs.values())
        scheme_label = "%s charges" % scheme.title()
        extra = {"sums": {"f_plus": cond.get("sum_f_plus"),
                          "f_minus": cond.get("sum_f_minus")},
                 "note": cond.get("normalisation_note")}

    mol = molecule_from_project(project, ctxdata["job_stem"])
    if mol.natoms != np.asarray(values).size:
        raise BuildError(
            "The descriptor has %d values but the geometry has %d atoms."
            % (np.asarray(values).size, mol.natoms))
    mol, orient = oriented(mol, ctxdata["structure"])
    bonds = _perceive(mol, ctxdata["structure"])
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "values": np.asarray(values), "kind": kind, "mode": "CONDENSED",
            "source": source, "scheme_label": scheme_label,
            "validation": validation, "extra": extra,
            "convention": colormaps.convention(_conv_key(kind))}


def _conv_key(kind: str) -> str:
    return {qfukui.F_PLUS: "fukui_plus", qfukui.F_MINUS: "fukui_minus",
            qfukui.DUAL: "dual_descriptor"}.get(kind, "dual_descriptor")


def _prepare_fukui_volumetric(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    s = ctxdata["fukui"]
    prefs = ctxdata["prefs"]
    cache = ctxdata["cache"]

    roles = {}
    for role, chosen in ((discovery.ROLE_REFERENCE, s.job_n),
                         (discovery.ROLE_PLUS, s.job_np1),
                         (discovery.ROLE_MINUS, s.job_nm1)):
        j = project.job(chosen) if chosen not in ("", "NONE") else None
        if j is None:
            found = project.by_role(role)
            j = found[0] if found else None
        roles[role] = j
    missing = [k for k, v in roles.items() if v is None]
    if missing:
        raise BuildError(
            "Volumetric Fukui needs density cubes (or .gbw files) for N, N+1 "
            "and N-1. Missing: %s." % ", ".join(missing))

    validation: Dict[str, Any] = {}
    if s.strict_validation:
        v = qfukui.validate(n_out=roles[discovery.ROLE_REFERENCE].output,
                            np1_out=roles[discovery.ROLE_PLUS].output,
                            nm1_out=roles[discovery.ROLE_MINUS].output)
        validation = v.as_dict()
        if not v.ok:
            raise BuildError(
                "These calculations are not a valid N-1/N/N+1 set:\n  "
                + "\n  ".join(v.blocking))
        for w in v.warnings:
            progress.log(w, "WARNING")

    cubes: Dict[str, qcube.CubeFile] = {}
    for i, (role, job) in enumerate(roles.items()):
        cancel.check()
        progress.report(0.1 + 0.2 * i, "density cube for %s" % role)
        path = None
        for e in job.cubes():
            if any(h in e.name.lower() for h in ("density", "eldens", "rho")):
                path = e.path
                break
        if path is None:
            path = obtain_cube("density", project, job, prefs, cache, progress,
                               cancel, manifest=ctxdata.get("manifest"))
        cubes[role] = load_cube(path, ctxdata["max_points"], progress)

    n, p, m = (cubes[discovery.ROLE_REFERENCE], cubes[discovery.ROLE_PLUS],
               cubes[discovery.ROLE_MINUS])
    geom = qgrids.check_molecules(n.numbers, n.coords, p.numbers, p.coords)
    geom2 = qgrids.check_molecules(n.numbers, n.coords, m.numbers, m.coords)
    if not (geom.ok and geom2.ok):
        raise BuildError("The three cubes do not describe the same structure:\n  "
                         + "\n  ".join(geom.blocking + geom2.blocking))

    progress.report(0.75, "combining densities")
    field, meta = qfukui.compute_field(s.kind, n.grid, p.grid, m.grid)

    mol = geometry.Molecule(n.numbers, n.coords, title=project.name)
    mol, orient = oriented(mol, ctxdata["structure"])
    bonds = _perceive(mol, ctxdata["structure"])
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "grid": orient_grid(field, orient), "kind": s.kind,
            "mode": "VOLUMETRIC", "meta": meta, "validation": validation,
            "convention": colormaps.convention(_conv_key(s.kind)),
            "sources": [c.path for c in (n, p, m)]}


def prepare_nci(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    cap = project.capabilities.get("nci")
    if cap is None or not cap.available:
        raise BuildError("NCI data is unavailable. "
                         + (cap.explain() if cap else ""))
    if cap.needs_generation:
        raise BuildError(
            "NCI cubes have not been generated yet. Use 'Generate NCI cubes' "
            "in the Property panel (this runs Multiwfn).")

    a, b = cap.sources[0], cap.sources[1]
    progress.report(0.15, "reading RDG cube")
    ca = load_cube(a, ctxdata["max_points"], progress)
    cancel.check()
    progress.report(0.45, "reading sign(λ₂)ρ cube")
    cb = load_cube(b, ctxdata["max_points"], progress)

    # Confirm which is which from the values, not only from the filename.
    role_a = qnci.role_from_statistics(ca.grid)
    role_b = qnci.role_from_statistics(cb.grid)
    if role_a == "signed_density" and role_b == "rdg":
        ca, cb = cb, ca
        a, b = b, a
    rdg, sgn = ca, cb

    data, prov = qnci.prepare(rdg.grid, sgn.grid)
    mol = geometry.Molecule(rdg.numbers, rdg.coords, title=project.name)
    mol, orient = oriented(mol, ctxdata["structure"])
    bonds = _perceive(mol, ctxdata["structure"])
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "nci": data,
            "rdg_grid": orient_grid(data.rdg, orient),
            "signed_grid": orient_grid(data.signed_density, orient),
            "rdg_path": a, "signed_path": b, "provenance": prov}


def prepare_qtaim(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    cpprop = project.multiwfn.get("cpprop")
    if not cpprop:
        raise BuildError(
            "No CPprop.txt found. Run the Multiwfn topology analysis first "
            "(Property panel -> Generate QTAIM).")
    progress.report(0.2, "reading critical points")
    coll = mw.parse_cpprop(cpprop)

    mol = molecule_from_project(project, ctxdata["job_stem"])
    coll.assign_ncp_atoms(mol.coords)
    n_assigned = coll.assign_bcp_atoms(mol.numbers, mol.coords)
    progress.log("Assigned %d of %d bond critical points to atom pairs."
                 % (n_assigned, len(coll.by_type(mw.CP_BOND))))

    paths_file = project.multiwfn.get("paths")
    if paths_file:
        try:
            paths, pmeta = mw.parse_paths(paths_file)
            coll.paths = paths
            coll.path_meta = [pmeta]
            progress.log("Loaded %d traced bond paths." % len(paths))
        except (OSError, ValueError) as exc:
            progress.log("Could not read %s: %s"
                         % (os.path.basename(paths_file), exc), "WARNING")

    mol_oriented, orient = oriented(mol, ctxdata["structure"])
    for cp in coll.points:
        cp.position = transform_points(cp.position.reshape(1, 3), orient)[0]
    coll.paths = [transform_points(p, orient) for p in coll.paths]
    bonds = _perceive(mol_oriented, ctxdata["structure"])

    ph = coll.poincare_hopf()
    if not ph[1]:
        progress.log(ph[2], "WARNING")
    return {"molecule": mol_oriented, "bonds": bonds, "orientation": orient,
            "cps": coll, "source": cpprop, "poincare_hopf": ph}


def prepare_excited(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    s = ctxdata["excited"]
    sel = s.state
    if sel in ("", "NONE"):
        raise BuildError("No excited state selected.")
    stem, _, idx = sel.partition(":")
    job = project.job(stem)
    if job is None or job.output is None:
        raise BuildError("Job '%s' is not available." % stem)
    st = next((x for x in job.output.excited_states if str(x.index) == idx), None)
    if st is None:
        raise BuildError("State %s not found in '%s'." % (idx, stem))

    # Look for ready-made cubes first; generating NTOs needs orca_plot's
    # CIS menus, which vary between versions.
    want = {"NTO": ("nto",), "DIFFERENCE": ("diff",),
            "ATTACH_DETACH": ("attach", "detach"),
            "TRANSITION": ("trans",), "NDO": ("ndo",)}[s.kind]
    found = []
    for e in project.all_cubes():
        low = e.name.lower()
        if any(w in low for w in want) and (idx in low or "s%s" % idx in low):
            found.append(e.path)
    if not found:
        for e in project.all_cubes():
            if any(w in e.name.lower() for w in want):
                found.append(e.path)
    if not found:
        raise BuildError(
            "No %s cube found for state %s.\n"
            "Generate it with orca_plot (menu 6/7 for CIS/TD-DFT densities) "
            "using '%s' and its .cis file, then rescan the project."
            % (s.kind, idx, os.path.basename(job.gbw_path or "the .gbw")))

    progress.report(0.4, "reading %s" % os.path.basename(found[0]))
    cf = load_cube(found[0], ctxdata["max_points"], progress)
    mol = geometry.Molecule(cf.numbers, cf.coords, title=project.name)
    mol, orient = oriented(mol, ctxdata["structure"])
    bonds = _perceive(mol, ctxdata["structure"])
    return {"molecule": mol, "bonds": bonds, "orientation": orient,
            "grid": orient_grid(cf.grid, orient), "state": st,
            "cube_path": found[0], "extra_paths": found[1:],
            "kind": s.kind,
            "caption": "S%d  %.2f eV  %.0f nm  f = %.4f"
                       % (st.index, st.energy_ev or 0, st.wavelength_nm or 0,
                          st.fosc or 0)}


def prepare_spectrum(ctxdata, progress, cancel) -> Dict[str, Any]:
    project = ctxdata["project"]
    s = ctxdata["spectrum"]
    job = project.job(s.job) if s.job not in ("", "NONE") else None
    if job is None:
        td = project.tddft_jobs()
        job = td[0] if td else None
    if job is None or job.output is None or not job.output.excited_states:
        raise BuildError("No TD-DFT excited states available in this project.")

    trans = qspectra.transitions_from_orca(job.output.excited_states)
    if s.source == "MAPSPC":
        exe = ctxdata["prefs"].resolve("orca_mapspc")
        ok, why = qtools.validate_executable(exe)
        if not ok:
            raise BuildError("orca_mapspc is not usable (%s)." % why)
        progress.report(0.3, "running orca_mapspc")
        workdir = ctxdata["cache"].workdir("mapspc")
        outs, run = qtools.run_orca_mapspc(
            exe, job.out_path, workdir, "ABS",
            fwhm_cm=s.fwhm if s.fwhm_unit == "cm1" else s.fwhm * 8065.54,
            n_points=s.n_points, cancel=cancel)
        if ctxdata.get("manifest") is not None:
            ctxdata["manifest"].add_command(run, purpose="broaden UV/Vis spectrum")
        dat = next((o for o in outs if o.endswith(".dat")), None)
        if dat is None:
            raise BuildError("orca_mapspc produced no .dat file.")
        x, y, meta = qspectra.read_mapspc_dat(dat)
        spec = qspectra.Spectrum(x, y, meta["axis"], trans,
                                 {"source": "orca_mapspc",
                                  "command": run.command_line(),
                                  "fwhm": s.fwhm, "fwhm_unit": s.fwhm_unit})
    else:
        progress.report(0.5, "broadening")
        spec = qspectra.build_spectrum(
            trans, axis=s.axis, shape=s.shape, fwhm=s.fwhm,
            fwhm_unit=s.fwhm_unit,
            x_min=None if s.auto_range else s.x_min,
            x_max=None if s.auto_range else s.x_max,
            n_points=s.n_points, normalize=s.normalize,
            scale_shift_ev=s.energy_shift)
    return {"spectrum": spec, "job": job.stem, "source": job.out_path,
            "n_states": len(job.output.excited_states),
            "level_of_theory": job.output.level_of_theory(),
            "method": job.output.tddft_method}


PREPARERS: Dict[str, Callable] = {
    "STRUCTURE": prepare_structure,
    "ORBITAL": prepare_scalar_field,
    "DENSITY": prepare_scalar_field,
    "SPIN_DENSITY": prepare_scalar_field,
    "ESP": prepare_esp,
    "CHARGES": prepare_charges,
    "FUKUI": prepare_fukui,
    "EXCITED": prepare_excited,
    "SPECTRUM": prepare_spectrum,
    "QTAIM": prepare_qtaim,
    "NCI": prepare_nci,
}
