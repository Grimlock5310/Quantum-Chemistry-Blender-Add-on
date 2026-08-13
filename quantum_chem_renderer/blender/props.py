"""Scene property groups: every setting that defines a figure.

Settings are grouped by the panel they appear in, and every group can be
serialised to a plain dict for the project manifest, so a published figure can
be reproduced exactly.
"""

from __future__ import annotations

import os
from typing import Any, Dict, List, Tuple

import bpy
from bpy.props import (BoolProperty, CollectionProperty, EnumProperty,
                       FloatProperty, FloatVectorProperty, IntProperty,
                       PointerProperty, StringProperty)
from bpy.types import PropertyGroup

from ..qcr import colormaps, discovery, elements, fukui as qfukui
from ..qcr import spectra as qspectra
from . import materials, state


# ---------------------------------------------------------------------------
# Enum item helpers
# ---------------------------------------------------------------------------
COLORMAP_ITEMS = [
    (name, name.replace("_", " ").title(),
     colormaps.MAPS[name].description
     + ("  [colourblind-safe]" if colormaps.MAPS[name].colorblind_safe else ""))
    for name in sorted(colormaps.MAPS)
]

PALETTE_ITEMS = [
    (name, name.replace("_", " ").title(),
     elements.PALETTE_DESCRIPTIONS.get(name, ""))
    for name in ("jmol", "chemcraft", "dark_background")
]

PHASE_ITEMS = [
    (name, name.replace("_", " ").title(),
     colormaps.PHASE_DESCRIPTIONS.get(name, "")
     + ("  [colourblind-safe]" if name in colormaps.PHASE_COLORBLIND_SAFE
        else ""))
    for name in colormaps.PHASE_COLORS
]

#: Order shown in the UI, mattest first.
STRUCTURE_MATERIAL_ITEMS = [
    (key, key.title(), materials.STRUCTURE_MATERIAL_DESCRIPTIONS[key])
    for key in ("MATTE", "PLASTIC", "GLOSSY", "MIRROR", "GLASS")
]

PROPERTY_ITEMS = [
    ("STRUCTURE", "Structure only", "Atoms and bonds, no scalar field",
     "MESH_DATA", 0),
    ("ORBITAL", "Molecular orbital", "HOMO, LUMO or any chosen orbital",
     "SHADING_RENDERED", 1),
    ("DENSITY", "Electron density", "Total electron density isosurface",
     "OUTLINER_OB_METABALL", 2),
    ("SPIN_DENSITY", "Spin density", "Alpha minus beta density", "FORCE_MAGNETIC", 3),
    ("ESP", "MEP / ESP surface", "Density surface coloured by electrostatic "
     "potential", "COLOR", 4),
    ("CHARGES", "Atomic charges", "Atoms coloured and labelled by partial charge",
     "FONT_DATA", 5),
    ("FUKUI", "Fukui / dual descriptor", "Reactivity descriptors from N, N+1 "
     "and N-1", "DRIVER", 6),
    ("EXCITED", "Excited-state density", "NTOs, attachment/detachment and "
     "difference densities", "LIGHT_SUN", 7),
    ("SPECTRUM", "UV/Vis spectrum", "TD-DFT absorption spectrum", "IPO_EASE_IN_OUT", 8),
    ("QTAIM", "QTAIM topology", "Critical points and bond paths", "PARTICLES", 9),
    ("NCI", "NCI / RDG", "Non-covalent interaction surfaces", "MOD_FLUIDSIM", 10),
]


def _cached_items(key: str, items: List[Tuple[str, str, str]]):
    state.ENUM_CACHE[key] = items
    return items


def job_items(self, context):
    """Jobs found in the current project (dynamic)."""
    scn = getattr(context, "scene", None)
    props = getattr(scn, "qcr", None) if scn else None
    if props is None:
        return _cached_items("jobs", [("NONE", "No project", "")])
    project = state.get_project(props.project_path)
    if project is None or not project.jobs:
        return _cached_items("jobs", [("NONE", "No project scanned", "")])
    items = []
    for j in project.job_list():
        desc = j.role_evidence or ""
        label = j.stem if j.role == discovery.ROLE_OTHER else \
            "%s  [%s]" % (j.stem, j.role)
        items.append((j.stem, label, desc))
    return _cached_items("jobs", items or [("NONE", "No jobs", "")])


def cube_items(self, context):
    scn = getattr(context, "scene", None)
    props = getattr(scn, "qcr", None) if scn else None
    if props is None:
        return _cached_items("cubes", [("NONE", "No project", "")])
    project = state.get_project(props.project_path)
    if project is None:
        return _cached_items("cubes", [("NONE", "No project scanned", "")])
    items = [(e.path, e.name, "%s  (%.1f MB)" % (e.path, e.size / 1e6))
             for e in project.all_cubes()]
    return _cached_items("cubes", items or [("NONE", "No cube files found", "")])


def charge_scheme_items(self, context):
    scn = getattr(context, "scene", None)
    props = getattr(scn, "qcr", None) if scn else None
    found: List[Tuple[str, str, str]] = []
    if props is not None:
        project = state.get_project(props.project_path)
        if project is not None:
            schemes = set()
            for j in project.job_list():
                if j.output is not None:
                    schemes.update(j.output.charges)
            if "cdft" in project.multiwfn:
                schemes.add("hirshfeld_cdft")
            names = {
                "mulliken": ("Mulliken", "Basis-set dependent; use with care"),
                "loewdin": ("Löwdin", "Symmetrically orthogonalised Mulliken"),
                "hirshfeld": ("Hirshfeld", "Stockholder partitioning of the density"),
                "chelpg": ("CHELPG", "Fitted to reproduce the electrostatic potential"),
                "mbis": ("MBIS", "Minimal-basis iterative stockholder"),
                "hirshfeld_cdft": ("Hirshfeld (Multiwfn CDFT)",
                                   "From Multiwfn's CDFT.txt"),
            }
            for s in sorted(schemes):
                lab, desc = names.get(s, (s.title(), ""))
                found.append((s, lab, desc))
    return _cached_items("charges", found or [("NONE", "No charges found", "")])


def excited_state_items(self, context):
    scn = getattr(context, "scene", None)
    props = getattr(scn, "qcr", None) if scn else None
    if props is None:
        return _cached_items("states", [("NONE", "No project", "")])
    project = state.get_project(props.project_path)
    if project is None:
        return _cached_items("states", [("NONE", "No project scanned", "")])
    items = []
    for j in project.tddft_jobs():
        for st in j.output.excited_states:
            items.append((
                "%s:%d" % (j.stem, st.index),
                "S%d  %.2f eV  %.0f nm  f=%.4f"
                % (st.index, st.energy_ev or 0.0, st.wavelength_nm or 0.0,
                   st.fosc or 0.0),
                st.describe()))
    return _cached_items("states", items or [("NONE", "No excited states", "")])


# ---------------------------------------------------------------------------
# Property groups
# ---------------------------------------------------------------------------
class QCR_StructureSettings(PropertyGroup):
    style: EnumProperty(
        name="Style", default="BALL_STICK",
        items=[("BALL_STICK", "Ball and stick", "Spheres joined by cylinders"),
               ("LICORICE", "Licorice", "Uniform tubes, atoms as caps"),
               ("SPACE_FILLING", "Space filling", "van der Waals spheres"),
               ("WIREFRAME", "Wireframe", "Bonds only")])
    atom_scale: FloatProperty(name="Atom size", default=0.30, min=0.02, max=2.0,
                              description="Fraction of the covalent radius "
                                          "(or of the vdW radius for space filling)")
    bond_radius: FloatProperty(name="Bond radius", default=0.09, min=0.005,
                               max=0.6, unit="LENGTH")
    licorice_radius: FloatProperty(name="Licorice radius", default=0.16,
                                   min=0.01, max=0.6)
    sphere_subdivisions: IntProperty(name="Sphere detail", default=2, min=1, max=4)
    bond_sides: IntProperty(name="Bond sides", default=16, min=4, max=64)

    palette: EnumProperty(name="Colour palette", default="jmol",
                          items=PALETTE_ITEMS)
    material_style: EnumProperty(
        name="Material", default="PLASTIC", items=STRUCTURE_MATERIAL_ITEMS,
        description="Shading of the atoms and bonds")
    material_roughness: FloatProperty(
        name="Roughness", default=-1.0, min=-1.0, max=1.0,
        description="Override the style's roughness. -1 keeps the style "
                    "default; lower is glossier")
    max_atom_brightness: FloatProperty(
        name="Max brightness", default=0.90, min=0.40, max=1.0,
        description="Cap on how light an atom may be drawn on a light "
                    "background. Pure-white hydrogen disappears on a white "
                    "page; lowering this gives it a visible edge")
    atom_opacity: FloatProperty(
        name="Atom opacity", default=1.0, min=0.05, max=1.0,
        description="Make atoms and bonds partly transparent so a surface "
                    "around them stays readable")
    hydrogen_scale: FloatProperty(
        name="Hydrogen size", default=1.0, min=0.2, max=3.0,
        description="Extra scale on hydrogen spheres only. Raise it to about "
                    "1.5 for the larger white hydrogens seen in Chemcraft and "
                    "GaussView figures")

    show_hydrogens: BoolProperty(name="Show hydrogens", default=True)
    show_labels: BoolProperty(
        name="Atom labels", default=False,
        description="Draw element symbols on the atoms")
    label_mode: EnumProperty(
        name="Label", default="ELEMENT",
        items=[("ELEMENT", "Element", "C, H, N, O ..."),
               ("ELEMENT_INDEX", "Element + number", "C12, N3 ..."),
               ("INDEX", "Number only", "1-based atom number")])
    label_placement: EnumProperty(
        name="Placement", default="ON_ATOM",
        items=[("ON_ATOM", "On the atom", "Centred on the sphere, facing the "
                                          "camera -- the Chemcraft look"),
               ("ABOVE", "Above the atom", "Offset clear of the sphere")])
    label_color_mode: EnumProperty(
        name="Label colour", default="AUTO",
        items=[("AUTO", "Auto contrast", "Black on light atoms, white on dark"),
               ("FIXED", "Fixed", "One colour for every label")])
    label_color: FloatVectorProperty(
        name="Colour", subtype="COLOR", size=3, min=0.0, max=1.0,
        default=(0.05, 0.05, 0.05))
    atom_label_size: FloatProperty(name="Label size", default=0.30, min=0.02,
                                   max=3.0)
    hide_hydrogen_labels: BoolProperty(
        name="Skip hydrogen labels", default=False,
        description="Label every atom except hydrogen, which is usually too "
                    "crowded to read")
    label_elements: StringProperty(
        name="Label only", default="",
        description="Comma-separated element symbols or 1-based atom indices to "
                    "label; empty labels every atom")

    # bond perception
    use_mayer: BoolProperty(
        name="Use Mayer bond orders", default=True,
        description="Take connectivity and bond order from the ORCA Mayer "
                    "population analysis when it is present. This is the only "
                    "reliable way to decide metal-ligand bonding")
    mayer_threshold: FloatProperty(name="Bond-order threshold", default=0.15,
                                   min=0.0, max=2.0)
    tolerance: FloatProperty(name="Distance tolerance", default=1.20, min=0.8,
                             max=2.0,
                             description="Multiplier on the sum of covalent radii")
    metal_tolerance: FloatProperty(name="Metal tolerance", default=1.12, min=0.8,
                                   max=2.0)
    hydrogen_tolerance: FloatProperty(name="Hydrogen tolerance", default=1.15,
                                      min=0.8, max=2.0)
    metal_needs_donor: BoolProperty(
        name="Metals bond to donors only", default=True,
        description="Prevents nonsensical metal-carbon or metal-hydrogen bonds "
                    "created purely by distance")
    max_metal_coordination: IntProperty(name="Max coordination", default=8,
                                        min=0, max=16)
    bond_edits: StringProperty(
        name="Manual bonds", default="",
        description="Edits, one per line or comma separated: '+12-14 double' to "
                    "add, '-3-9' to remove. Indices are 1-based")

    # bond styling
    double_bond_offset: FloatProperty(name="Multiple-bond spacing", default=0.10,
                                      min=0.01, max=0.5)
    show_bond_orders: BoolProperty(
        name="Draw bond orders", default=True,
        description="Draw double and triple bonds as multiple cylinders and "
                    "coordination bonds as dashed tubes")
    dash_coordination: BoolProperty(name="Dash coordination bonds", default=True)
    split_bond_colors: BoolProperty(name="Two-tone bonds", default=True,
                                    description="Colour each half of a bond by "
                                                "its atom")

    # orientation
    orientation: EnumProperty(
        name="Orientation", default="PLANE",
        items=[("NONE", "As calculated", "Keep the original frame"),
               ("PRINCIPAL", "Principal axes", "Longest axis to +X"),
               ("PLANE", "Best-fit plane", "Molecular plane normal to the camera"),
               ("LOCKED", "Locked reference", "Align to the stored reference "
                                              "orientation")])
    mass_weighted: BoolProperty(name="Mass weighted", default=True)
    lock_orientation: BoolProperty(
        name="Lock across series", default=False,
        description="Store this orientation and reuse it for every compound in "
                    "a batch so figures are directly comparable")
    locked_matrix: FloatVectorProperty(name="Locked matrix", size=9,
                                       default=(1, 0, 0, 0, 1, 0, 0, 0, 1))


class QCR_SurfaceSettings(PropertyGroup):
    isovalue: FloatProperty(
        name="Isovalue", default=0.03, min=1e-6, max=10.0, precision=5,
        step=0.1, description="Isosurface value in atomic units")
    link_phases: BoolProperty(
        name="Link ±", default=True,
        description="Use the same magnitude for the positive and negative lobe")
    isovalue_negative: FloatProperty(name="Negative isovalue", default=0.03,
                                     min=1e-6, max=10.0, precision=5)
    show_positive: BoolProperty(name="Positive lobe", default=True)
    show_negative: BoolProperty(name="Negative lobe", default=True)

    color_positive: FloatVectorProperty(
        name="Positive", subtype="COLOR", size=3, min=0.0, max=1.0,
        default=(0.878, 0.188, 0.188))
    color_negative: FloatVectorProperty(
        name="Negative", subtype="COLOR", size=3, min=0.0, max=1.0,
        default=(0.129, 0.314, 0.878))
    opacity_positive: FloatProperty(name="Positive opacity", default=1.0,
                                    min=0.0, max=1.0)
    opacity_negative: FloatProperty(name="Negative opacity", default=1.0,
                                    min=0.0, max=1.0)
    phase_preset: EnumProperty(name="Phase colours", default="classic",
                               items=PHASE_ITEMS)

    material: EnumProperty(
        name="Material", default="SOLID",
        items=[("SOLID", "Solid", "Opaque diffuse surface"),
               ("TRANSLUCENT", "Translucent", "Partially transparent"),
               ("GLASS", "Glass", "Refractive, best in Cycles"),
               ("MATTE", "Matte", "Fully diffuse, no specular highlight")])

    resolution: EnumProperty(
        name="Resolution", default="PREVIEW",
        items=[("PREVIEW", "Preview", "Decimated grid, fast"),
               ("FULL", "Full", "Every voxel, publication quality")])
    smoothing: IntProperty(
        name="Smoothing", default=0, min=0, max=20,
        description="Taubin smoothing passes. Moves vertices, so it is recorded "
                    "in the manifest; leave at 0 for strict fidelity")
    prune_specks: BoolProperty(name="Remove specks", default=True,
                               description="Drop isolated fragments smaller "
                                           "than a few triangles")
    min_component_faces: IntProperty(name="Min faces", default=12, min=0, max=5000)
    crop_margin: FloatProperty(
        name="Crop margin", default=3.0, min=0.0, max=20.0, unit="LENGTH",
        description="Trim the grid to the molecule plus this margin before "
                    "extraction. Retained voxels are unchanged")
    shade_smooth: BoolProperty(name="Smooth shading", default=True)
    auto_isovalue: BoolProperty(
        name="Auto isovalue", default=False,
        description="Choose an isovalue enclosing a fixed fraction of the field")
    auto_fraction: FloatProperty(name="Enclosed fraction", default=0.80,
                                 min=0.05, max=0.999)


class QCR_ESPSettings(PropertyGroup):
    density_isovalue: FloatProperty(
        name="Density isovalue", default=0.002, min=1e-6, max=1.0, precision=5,
        description="Electron-density value defining the molecular surface "
                    "(0.002 a.u. is the usual choice)")
    colormap: EnumProperty(name="Colour map", items=COLORMAP_ITEMS,
                           default="bwr_esp")
    unit: EnumProperty(
        name="Units", default="AU",
        items=[("AU", "a.u. (hartree/e)", ""), ("EV", "eV", ""),
               ("KCAL", "kcal/(mol·e)", "")])
    auto_range: BoolProperty(name="Auto range", default=True)
    range_percentile: FloatProperty(name="Percentile", default=98.0, min=50.0,
                                    max=100.0)
    vmin: FloatProperty(name="Min", default=-0.05, precision=5)
    vmax: FloatProperty(name="Max", default=0.05, precision=5)
    symmetric: BoolProperty(name="Symmetric range", default=True)
    lock_range: BoolProperty(
        name="Lock range", default=False,
        description="Keep this colour range for every compound in a batch so "
                    "the colours mean the same thing in each figure")
    show_extrema: BoolProperty(name="Mark min/max", default=False)
    extrema_count: IntProperty(name="Markers", default=3, min=1, max=20)
    show_colorbar: BoolProperty(name="Colour bar", default=True)


class QCR_ChargeSettings(PropertyGroup):
    scheme: EnumProperty(name="Scheme", items=charge_scheme_items)
    colormap: EnumProperty(name="Colour map", items=COLORMAP_ITEMS,
                           default="coolwarm_cb")
    auto_range: BoolProperty(name="Auto range", default=True)
    vmin: FloatProperty(name="Min", default=-0.5, precision=4)
    vmax: FloatProperty(name="Max", default=0.5, precision=4)
    lock_range: BoolProperty(name="Lock range across series", default=False)
    show_labels: BoolProperty(name="Numeric labels", default=True)
    label_format: StringProperty(name="Format", default="%.2f")
    label_size: FloatProperty(name="Label size", default=0.35, min=0.02, max=3.0)
    label_filter: StringProperty(
        name="Label only", default="",
        description="Comma-separated element symbols or 1-based indices; empty "
                    "labels every atom")
    label_threshold: FloatProperty(
        name="Label threshold", default=0.0, min=0.0, max=5.0,
        description="Only label atoms whose |charge| exceeds this")
    difference_mode: BoolProperty(
        name="Charge difference", default=False,
        description="Show the difference between two jobs instead of absolute "
                    "charges")
    difference_job: EnumProperty(name="Reference job", items=job_items)


class QCR_FukuiSettings(PropertyGroup):
    kind: EnumProperty(
        name="Descriptor", default=qfukui.DUAL,
        items=[(qfukui.F_PLUS, "f⁺ (nucleophilic attack)",
                "rho(N+1) - rho(N)"),
               (qfukui.F_MINUS, "f⁻ (electrophilic attack)",
                "rho(N) - rho(N-1)"),
               (qfukui.F_ZERO, "f⁰ (radical attack)",
                "[f⁺ + f⁻] / 2"),
               (qfukui.DUAL, "Δf dual descriptor", "f⁺ - f⁻")])
    mode: EnumProperty(
        name="Mode", default="CONDENSED",
        items=[("CONDENSED", "Condensed (per atom)",
                "Atom-resolved indices from charges or Multiwfn CDFT.txt"),
               ("VOLUMETRIC", "Volumetric (3-D)",
                "Isosurfaces from density cubes")])
    job_n: EnumProperty(name="N", items=job_items)
    job_np1: EnumProperty(name="N+1", items=job_items)
    job_nm1: EnumProperty(name="N-1", items=job_items)
    isovalue: FloatProperty(name="Isovalue", default=0.002, min=1e-7, max=1.0,
                            precision=6)
    colormap: EnumProperty(name="Colour map", items=COLORMAP_ITEMS,
                           default="coolwarm_cb")
    auto_range: BoolProperty(name="Auto range", default=True)
    vmin: FloatProperty(name="Min", default=-0.05, precision=5)
    vmax: FloatProperty(name="Max", default=0.05, precision=5)
    lock_range: BoolProperty(name="Lock range across series", default=False)
    show_labels: BoolProperty(name="Numeric labels", default=False)
    top_sites: IntProperty(name="Highlight top sites", default=0, min=0, max=50)
    strict_validation: BoolProperty(
        name="Strict validation", default=True,
        description="Refuse to combine calculations whose geometry, method or "
                    "electron count are inconsistent")


class QCR_ExcitedSettings(PropertyGroup):
    state: EnumProperty(name="State", items=excited_state_items)
    kind: EnumProperty(
        name="Representation", default="NTO",
        items=[("NTO", "Natural transition orbitals", "Hole/electron pair"),
               ("DIFFERENCE", "Difference density",
                "rho(excited) - rho(ground)"),
               ("ATTACH_DETACH", "Attachment / detachment",
                "Positive and negative parts of the difference density"),
               ("TRANSITION", "Transition density",
                "Ground-to-excited transition density"),
               ("NDO", "Natural difference orbitals",
                "Eigenvectors of the difference density matrix")])
    n_pairs: IntProperty(name="NTO pairs", default=1, min=1, max=10)
    show_weights: BoolProperty(name="Show weights", default=True)
    isovalue: FloatProperty(name="Isovalue", default=0.02, min=1e-6, max=10.0,
                            precision=5)


class QCR_SpectrumSettings(PropertyGroup):
    source: EnumProperty(
        name="Source", default="PARSED",
        items=[("PARSED", "ORCA output", "Broaden the parsed transitions"),
               ("MAPSPC", "orca_mapspc", "Use ORCA's own broadening utility"),
               ("FILE", "Data file", "Read a .dat/.csv spectrum")])
    job: EnumProperty(name="Job", items=job_items)
    axis: EnumProperty(
        name="Axis", default=qspectra.AXIS_NM,
        items=[(qspectra.AXIS_NM, "Wavelength (nm)", ""),
               (qspectra.AXIS_EV, "Energy (eV)", ""),
               (qspectra.AXIS_CM1, "Wavenumber (cm⁻¹)", "")])
    shape: EnumProperty(
        name="Line shape", default=qspectra.SHAPE_GAUSSIAN,
        items=[(qspectra.SHAPE_GAUSSIAN, "Gaussian", ""),
               (qspectra.SHAPE_LORENTZIAN, "Lorentzian", "")])
    fwhm: FloatProperty(name="FWHM", default=3000.0, min=1.0, max=50000.0)
    fwhm_unit: EnumProperty(
        name="FWHM unit", default=qspectra.AXIS_CM1,
        items=[(qspectra.AXIS_CM1, "cm⁻¹", ""), (qspectra.AXIS_EV, "eV", "")])
    x_min: FloatProperty(name="From", default=200.0)
    x_max: FloatProperty(name="To", default=800.0)
    auto_range: BoolProperty(name="Auto range", default=True)
    n_points: IntProperty(name="Points", default=2000, min=100, max=20000)
    normalize: BoolProperty(name="Normalise", default=False)
    show_sticks: BoolProperty(name="Show sticks", default=True)
    fill_curve: BoolProperty(name="Fill under curve", default=False)
    energy_shift: FloatProperty(
        name="Energy shift (eV)", default=0.0, min=-5.0, max=5.0,
        description="Rigid shift applied to every transition. Recorded in the "
                    "manifest so a shifted spectrum is never mistaken for raw")
    lock_axes: BoolProperty(name="Lock axes across series", default=True)
    width_mm: FloatProperty(name="Width (mm)", default=90.0, min=20.0, max=400.0)
    height_mm: FloatProperty(name="Height (mm)", default=62.0, min=20.0, max=400.0)
    font_pt: FloatProperty(name="Font (pt)", default=8.0, min=4.0, max=24.0)
    export_csv: BoolProperty(name="Export CSV", default=True)
    export_svg: BoolProperty(name="Export SVG", default=True)


class QCR_QTAIMSettings(PropertyGroup):
    show_ncp: BoolProperty(name="Nuclear (3,−3)", default=False)
    show_bcp: BoolProperty(name="Bond (3,−1)", default=True)
    show_rcp: BoolProperty(name="Ring (3,+1)", default=True)
    show_ccp: BoolProperty(name="Cage (3,+3)", default=True)
    show_paths: BoolProperty(name="Bond paths", default=True)
    allow_path_proxy: BoolProperty(
        name="Allow path proxies", default=True,
        description="When Multiwfn did not export traced gradient paths, draw a "
                    "smooth curve through each bond critical point instead. "
                    "These are labelled as proxies, not traced paths")
    cp_radius: FloatProperty(name="Point size", default=0.10, min=0.01, max=0.5)
    path_radius: FloatProperty(name="Path radius", default=0.025, min=0.002,
                               max=0.2)
    thin_structure: BoolProperty(
        name="Thin structure", default=True,
        description="Draw the molecule with thin bonds while showing topology, "
                    "so critical points and bond paths are not buried inside "
                    "the bond cylinders. Only affects the QTAIM view")
    color_bcp: FloatVectorProperty(name="BCP", subtype="COLOR", size=3,
                                   default=(0.85, 0.15, 0.15), min=0.0, max=1.0)
    color_rcp: FloatVectorProperty(name="RCP", subtype="COLOR", size=3,
                                   default=(0.15, 0.55, 0.95), min=0.0, max=1.0)
    color_ccp: FloatVectorProperty(name="CCP", subtype="COLOR", size=3,
                                   default=(0.20, 0.75, 0.35), min=0.0, max=1.0)
    color_ncp: FloatVectorProperty(name="NCP", subtype="COLOR", size=3,
                                   default=(0.55, 0.55, 0.55), min=0.0, max=1.0)
    color_path: FloatVectorProperty(name="Path", subtype="COLOR", size=3,
                                    default=(0.20, 0.20, 0.20), min=0.0, max=1.0)
    color_by_property: BoolProperty(name="Colour points by property", default=False)
    property_name: EnumProperty(
        name="Property", default="density_of_all_electrons",
        items=[("density_of_all_electrons", "ρ (electron density)", ""),
               ("laplacian_of_electron_density", "∇²ρ (Laplacian)", ""),
               ("ellipticity_of_electron_density", "ε (ellipticity)", ""),
               ("energy_density_e_r_or_h_r", "H(r) (energy density)", ""),
               ("lagrangian_kinetic_energy_g_r", "G(r) (kinetic)", "")])
    colormap: EnumProperty(name="Colour map", items=COLORMAP_ITEMS,
                           default="viridis")
    label_bcps: BoolProperty(name="Label BCPs", default=False)
    label_format: StringProperty(name="Label", default="%.3f")
    metal_only: BoolProperty(name="Metal contacts only", default=False)


class QCR_NCISettings(PropertyGroup):
    rdg_isovalue: FloatProperty(name="RDG isovalue", default=0.5, min=0.01,
                                max=3.0, precision=3)
    density_cutoff: FloatProperty(
        name="Density cutoff", default=0.05, min=0.001, max=0.5, precision=4,
        description="Suppress the surface where |sign(λ₂)ρ| exceeds this; above "
                    "it the RDG surface is the covalent region, not an NCI "
                    "feature")
    colormap: EnumProperty(name="Colour map", items=COLORMAP_ITEMS,
                           default="nci_cb")
    vmin: FloatProperty(name="Min", default=-0.035, precision=4)
    vmax: FloatProperty(name="Max", default=0.035, precision=4)
    lock_range: BoolProperty(name="Lock range across series", default=True)
    show_colorbar: BoolProperty(name="Colour bar", default=True)
    export_scatter: BoolProperty(name="Export scatter plot", default=False)
    scatter_rdg_max: FloatProperty(name="Scatter RDG max", default=2.0, min=0.1,
                                   max=10.0)
    opacity: FloatProperty(name="Opacity", default=0.85, min=0.0, max=1.0)


class QCR_RenderSettings(PropertyGroup):
    engine: EnumProperty(
        name="Engine", default="EEVEE",
        items=[("EEVEE", "EEVEE", "Fast; good for previews and most figures"),
               ("CYCLES", "Cycles", "Path traced; best for glass and "
                                    "ambient occlusion")])
    samples: IntProperty(name="Samples", default=64, min=1, max=4096)
    resolution_x: IntProperty(name="Width (px)", default=2400, min=64, max=16384)
    resolution_y: IntProperty(name="Height (px)", default=1800, min=64, max=16384)
    dpi: IntProperty(name="DPI", default=300, min=72, max=1200,
                     description="Written into the PNG/TIFF metadata and used "
                                 "to report the physical figure size")
    background: EnumProperty(
        name="Background", default="WHITE",
        items=[("WHITE", "White", ""), ("TRANSPARENT", "Transparent", ""),
               ("DARK", "Dark", ""), ("CUSTOM", "Custom", "")])
    background_color: FloatVectorProperty(
        name="Colour", subtype="COLOR", size=3, min=0.0, max=1.0,
        default=(1.0, 1.0, 1.0))
    file_format: EnumProperty(
        name="Format", default="PNG",
        items=[("PNG", "PNG", "16-bit capable, lossless"),
               ("TIFF", "TIFF", "Preferred by some publishers"),
               ("OPEN_EXR", "OpenEXR", "Linear HDR, for further processing")])
    color_depth: EnumProperty(name="Depth", default="16",
                              items=[("8", "8-bit", ""), ("16", "16-bit", "")])
    camera_type: EnumProperty(
        name="Camera", default="ORTHO",
        items=[("ORTHO", "Orthographic", "No perspective distortion -- the "
                                         "default for scientific figures"),
               ("PERSP", "Perspective", "")])
    camera_view: EnumProperty(
        name="View", default="FRONT",
        items=[("FRONT", "Front (−Y)", ""), ("TOP", "Top (−Z)", ""),
               ("RIGHT", "Right (+X)", ""), ("ISO", "Isometric", ""),
               ("CURRENT", "Current viewport", "")])
    camera_margin: FloatProperty(name="Framing margin", default=1.15, min=1.0,
                                 max=3.0)
    lighting: EnumProperty(
        name="Lighting", default="STUDIO",
        items=[("STUDIO", "Neutral studio", "Three-point, colour neutral"),
               ("FLAT", "Flat", "Uniform ambient, no shadows"),
               ("RIM", "Rim", "Studio plus a rim light")])
    light_energy: FloatProperty(name="Light strength", default=1.0, min=0.0,
                                max=10.0)
    key_azimuth: FloatProperty(
        name="Key azimuth", default=-30.0, min=-180.0, max=180.0,
        description="Horizontal angle of the key light, measured to the right "
                    "of the viewing direction. Negative puts it to the left of "
                    "the viewer. Relative to the camera, so it follows the view")
    key_elevation: FloatProperty(
        name="Key elevation", default=35.0, min=-80.0, max=85.0,
        description="Vertical angle of the key light above the viewing "
                    "direction")
    light_contrast: FloatProperty(
        name="Contrast", default=0.0, min=0.0, max=1.0, subtype="FACTOR",
        description="Dim the fill and back lights relative to the key. Higher "
                    "contrast gives deeper shading, which is what separates a "
                    "white hydrogen from a white background")
    use_ao: BoolProperty(name="Ambient occlusion", default=True)
    ao_distance: FloatProperty(name="AO distance", default=1.0, min=0.01,
                               max=20.0)
    use_shadows: BoolProperty(name="Shadows", default=True)
    outline: BoolProperty(name="Outline", default=False,
                          description="Freestyle contour around objects")
    outline_thickness: FloatProperty(name="Outline width", default=1.2, min=0.1,
                                     max=10.0)
    view_transform: EnumProperty(
        name="View transform", default="STANDARD",
        items=[("STANDARD", "Standard", "Colours render as specified -- correct "
                                        "for scientific colour maps"),
               ("AGX", "AgX", "Filmic tone mapping; alters colour-mapped values"),
               ("FILMIC", "Filmic", "Legacy filmic tone mapping")])
    panel_label: StringProperty(name="Panel label", default="",
                                description="e.g. '(a)' -- drawn in the corner")
    title: StringProperty(
        name="Title", default="",
        description="Large heading drawn in the top-left corner, e.g. 'HOMO'")
    title_size: FloatProperty(name="Title size", default=0.055, min=0.01,
                              max=0.2)
    show_legend: BoolProperty(
        name="Legend", default=True,
        description="Master switch for the title, caption, colour bar and "
                    "phase swatches")
    show_phase_legend: BoolProperty(
        name="Phase swatches", default=True,
        description="The coloured +/- key for orbital and Fukui lobes. Turn it "
                    "off for a clean figure where the caption already states "
                    "the isovalue")
    isolate_figure: BoolProperty(
        name="Isolate figure", default=True,
        description="Hide every object this add-on did not create while "
                    "rendering, so the default cube and any other scene "
                    "content stay out of the figure. Nothing is deleted")
    output_dir: StringProperty(name="Output folder", subtype="DIR_PATH",
                               default="")
    filename_template: StringProperty(
        name="Filename",
        default="{compound}_{property}{state}_{settings}",
        description="Placeholders: {compound} {property} {state} {orbital} "
                    "{settings} {isovalue} {scheme} {date}")
    overwrite: BoolProperty(name="Overwrite existing", default=False)


class QCR_BatchItem(PropertyGroup):
    path: StringProperty(name="Folder", subtype="DIR_PATH", default="")
    name: StringProperty(name="Name", default="")
    enabled: BoolProperty(name="Include", default=True)
    status: StringProperty(name="Status", default="")


class QCR_BatchSettings(PropertyGroup):
    items: CollectionProperty(type=QCR_BatchItem)
    active_index: IntProperty(name="Active", default=0)
    lock_isovalue: BoolProperty(name="Same isovalue", default=True)
    lock_color_range: BoolProperty(name="Same colour range", default=True)
    lock_orientation: BoolProperty(name="Same orientation", default=True)
    lock_camera: BoolProperty(name="Same camera", default=True)
    reference_index: IntProperty(name="Reference", default=0, min=0)
    render_after_build: BoolProperty(name="Render each", default=True)
    keep_scenes: BoolProperty(name="Keep scenes", default=False,
                              description="Leave every compound in the file "
                                          "instead of clearing between renders")


class QCR_SceneProperties(PropertyGroup):
    # project
    project_path: StringProperty(
        name="Project folder", subtype="DIR_PATH", default="",
        description="ORCA job folder to scan. It is only ever read")
    project_name: StringProperty(name="Name", default="")
    scanned: BoolProperty(name="Scanned", default=False)
    scan_summary: StringProperty(name="Summary", default="")
    recursive_scan: BoolProperty(name="Include subfolders", default=True)
    active_job: EnumProperty(name="Job", items=job_items)

    # property selection
    property_type: EnumProperty(name="Property", items=PROPERTY_ITEMS,
                                default="STRUCTURE")
    orbital_index: IntProperty(name="Orbital", default=0, min=0)
    orbital_spin: EnumProperty(name="Spin", default="ALPHA",
                               items=[("ALPHA", "Alpha", ""),
                                      ("BETA", "Beta", "")])
    orbital_relative: EnumProperty(
        name="Relative to", default="ABSOLUTE",
        items=[("ABSOLUTE", "Absolute index", ""),
               ("HOMO", "HOMO offset", ""), ("LUMO", "LUMO offset", "")])
    orbital_offset: IntProperty(name="Offset", default=0, min=-200, max=200)
    manual_cube: EnumProperty(name="Cube file", items=cube_items)
    use_manual_cube: BoolProperty(name="Pick cube manually", default=False)

    # sub-groups
    structure: PointerProperty(type=QCR_StructureSettings)
    surface: PointerProperty(type=QCR_SurfaceSettings)
    esp: PointerProperty(type=QCR_ESPSettings)
    charges: PointerProperty(type=QCR_ChargeSettings)
    fukui: PointerProperty(type=QCR_FukuiSettings)
    excited: PointerProperty(type=QCR_ExcitedSettings)
    spectrum: PointerProperty(type=QCR_SpectrumSettings)
    qtaim: PointerProperty(type=QCR_QTAIMSettings)
    nci: PointerProperty(type=QCR_NCISettings)
    render: PointerProperty(type=QCR_RenderSettings)
    batch: PointerProperty(type=QCR_BatchSettings)

    # progress
    job_running: BoolProperty(name="Job running", default=False)
    job_label: StringProperty(name="Job", default="")
    job_progress: FloatProperty(name="Progress", default=0.0, min=0.0, max=1.0,
                                subtype="FACTOR")
    last_error: StringProperty(name="Last error", default="")

    # panel expansion
    show_diagnostics: BoolProperty(name="Diagnostics", default=False)
    show_advanced: BoolProperty(name="Advanced", default=False)


def settings_to_dict(props: "QCR_SceneProperties") -> Dict[str, Any]:
    """Snapshot every setting that affects a figure, for the manifest."""
    def grab(group) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for key in group.bl_rna.properties.keys():
            if key in ("rna_type", "name"):
                continue
            try:
                val = getattr(group, key)
            except AttributeError:
                continue
            if hasattr(val, "__len__") and not isinstance(val, str):
                try:
                    val = list(val)
                except TypeError:
                    val = str(val)
            if isinstance(val, (int, float, bool, str, list)):
                out[key] = val
        return out

    data: Dict[str, Any] = {
        "property_type": props.property_type,
        "active_job": props.active_job,
        "orbital_index": props.orbital_index,
        "orbital_spin": props.orbital_spin,
        "orbital_relative": props.orbital_relative,
        "orbital_offset": props.orbital_offset,
    }
    for name in ("structure", "surface", "esp", "charges", "fukui", "excited",
                 "spectrum", "qtaim", "nci", "render"):
        data[name] = grab(getattr(props, name))
    return data


CLASSES = (
    QCR_StructureSettings, QCR_SurfaceSettings, QCR_ESPSettings,
    QCR_ChargeSettings, QCR_FukuiSettings, QCR_ExcitedSettings,
    QCR_SpectrumSettings, QCR_QTAIMSettings, QCR_NCISettings,
    QCR_RenderSettings, QCR_BatchItem, QCR_BatchSettings, QCR_SceneProperties,
)


def register_scene_props() -> None:
    bpy.types.Scene.qcr = PointerProperty(type=QCR_SceneProperties)


def unregister_scene_props() -> None:
    if hasattr(bpy.types.Scene, "qcr"):
        del bpy.types.Scene.qcr
