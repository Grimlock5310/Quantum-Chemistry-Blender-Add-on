"""Native atom-and-bond geometry.

No dependency on Molecular Nodes or any other add-on.  Atoms are instanced
spheres (one mesh, many linked objects would be slow to select, so instead a
single joined mesh is built with numpy and pushed through ``foreach_set``),
bonds are cylinders oriented by a rotation matrix.

Building one mesh per *element* and one per *bond style* keeps the object
count at a handful even for a few hundred atoms, which keeps the viewport and
the render responsive.
"""

from __future__ import annotations

import math
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import bpy
import numpy as np
from mathutils import Matrix, Vector

from ..qcr import colormaps, elements, geometry
from . import materials

COLLECTION = "QCR Structure"
ATOM_PREFIX = "QCR_atoms_"
BOND_PREFIX = "QCR_bonds_"
LABEL_PREFIX = "QCR_label_"


# ---------------------------------------------------------------------------
# Collections and cleanup
# ---------------------------------------------------------------------------
def get_collection(name: str = COLLECTION,
                   parent: Optional[bpy.types.Collection] = None
                   ) -> bpy.types.Collection:
    coll = bpy.data.collections.get(name)
    if coll is None:
        coll = bpy.data.collections.new(name)
    target = parent or bpy.context.scene.collection
    if coll.name not in target.children:
        try:
            target.children.link(coll)
        except RuntimeError:
            pass
    return coll


def clear_collection(name: str) -> int:
    coll = bpy.data.collections.get(name)
    if coll is None:
        return 0
    n = 0
    for obj in list(coll.objects):
        data = obj.data
        bpy.data.objects.remove(obj, do_unlink=True)
        n += 1
        if data is not None and data.users == 0:
            if isinstance(data, bpy.types.Mesh):
                bpy.data.meshes.remove(data)
            elif isinstance(data, bpy.types.Curve):
                bpy.data.curves.remove(data)
    for child in list(coll.children):
        clear_collection(child.name)
        bpy.data.collections.remove(child)
    return n


def link(obj: bpy.types.Object, coll: bpy.types.Collection) -> bpy.types.Object:
    for c in list(obj.users_collection):
        c.objects.unlink(obj)
    coll.objects.link(obj)
    return obj


# ---------------------------------------------------------------------------
# Primitive templates
# ---------------------------------------------------------------------------
def _icosphere(subdivisions: int = 2) -> Tuple[np.ndarray, np.ndarray]:
    """Unit icosphere as (vertices, faces).  Built analytically so no operator
    call and no scene context are needed -- this works in background mode."""
    t = (1.0 + math.sqrt(5.0)) / 2.0
    verts = np.array([
        (-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0),
        (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
        (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)], dtype=np.float64)
    faces = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    verts = verts / np.linalg.norm(verts, axis=1)[:, None]
    vlist = [tuple(v) for v in verts]
    for _ in range(max(0, subdivisions - 1)):
        cache: Dict[Tuple[int, int], int] = {}
        new_faces = []

        def midpoint(a: int, b: int) -> int:
            key = (min(a, b), max(a, b))
            if key in cache:
                return cache[key]
            p = np.array(vlist[a]) + np.array(vlist[b])
            p = p / np.linalg.norm(p)
            vlist.append(tuple(p))
            cache[key] = len(vlist) - 1
            return cache[key]

        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            new_faces += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        faces = new_faces
    return np.array(vlist, dtype=np.float64), np.array(faces, dtype=np.int64)


def _cylinder(sides: int = 16, caps: bool = True
              ) -> Tuple[np.ndarray, List[Tuple[int, ...]]]:
    """Unit cylinder along +Z, radius 1, from z=0 to z=1."""
    ang = np.linspace(0.0, 2.0 * math.pi, sides, endpoint=False)
    ring = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    bottom = np.concatenate([ring, np.zeros((sides, 1))], axis=1)
    top = np.concatenate([ring, np.ones((sides, 1))], axis=1)
    verts = np.concatenate([bottom, top], axis=0)
    faces: List[Tuple[int, ...]] = []
    for i in range(sides):
        j = (i + 1) % sides
        faces.append((i, j, sides + j, sides + i))
    if caps:
        faces.append(tuple(range(sides - 1, -1, -1)))
        faces.append(tuple(range(sides, 2 * sides)))
    return verts, faces


# ---------------------------------------------------------------------------
# Mesh assembly
# ---------------------------------------------------------------------------
def _mesh_from_arrays(name: str, verts: np.ndarray,
                      faces: Sequence[Sequence[int]]) -> bpy.types.Mesh:
    me = bpy.data.meshes.new(name)
    if len(verts) == 0:
        return me
    me.from_pydata([tuple(v) for v in verts], [], [tuple(f) for f in faces])
    me.validate(verbose=False)
    me.update()
    return me


def _fast_mesh(name: str, verts: np.ndarray, faces: np.ndarray
               ) -> bpy.types.Mesh:
    """Build a triangle mesh from numpy arrays without Python-level loops."""
    me = bpy.data.meshes.new(name)
    nv, nf = len(verts), len(faces)
    if nv == 0 or nf == 0:
        return me
    me.vertices.add(nv)
    me.vertices.foreach_set("co", np.ascontiguousarray(
        verts, dtype=np.float32).ravel())
    loops = np.ascontiguousarray(faces, dtype=np.int32).ravel()
    me.loops.add(loops.size)
    me.loops.foreach_set("vertex_index", loops)
    me.polygons.add(nf)
    me.polygons.foreach_set("loop_start",
                            np.arange(0, loops.size, faces.shape[1],
                                      dtype=np.int32))
    me.polygons.foreach_set("loop_total",
                            np.full(nf, faces.shape[1], dtype=np.int32))
    me.update(calc_edges=True)
    me.validate(verbose=False)
    return me


def _roughness_override(settings):
    """``material_roughness`` is -1 when the style's own value should stand."""
    r = float(getattr(settings, "material_roughness", -1.0))
    return None if r < 0.0 else r


def build_atoms(mol: geometry.Molecule, settings, coll: bpy.types.Collection,
                colors: Optional[np.ndarray] = None,
                radii: Optional[np.ndarray] = None,
                name_suffix: str = "",
                background: str = "WHITE",
                palette: str = "jmol") -> List[bpy.types.Object]:
    """One joined mesh per element (or one for all atoms when per-atom colours
    are supplied)."""
    if mol.natoms == 0:
        return []
    style = settings.style
    show_h = settings.show_hydrogens
    sub = int(settings.sphere_subdivisions)
    base_v, base_f = _icosphere(sub)

    idx = np.arange(mol.natoms)
    if not show_h:
        idx = idx[mol.numbers != 1]
    if idx.size == 0:
        return []
    if style == "WIREFRAME":
        return []

    if style == "SPACE_FILLING":
        r = np.array([elements.vdw_radius(int(z)) for z in mol.numbers])
        scale = float(settings.atom_scale) * 3.0
        r = r * min(1.0, scale)
    elif style == "LICORICE":
        r = np.full(mol.natoms, float(settings.licorice_radius))
    else:
        r = np.array([elements.covalent_radius(int(z)) for z in mol.numbers])
        r = r * float(settings.atom_scale)
    # Hydrogen is small enough that the standard covalent radius makes it a
    # dot; published ball-and-stick figures usually enlarge it.
    h_scale = float(getattr(settings, "hydrogen_scale", 1.0))
    if h_scale != 1.0 and style != "SPACE_FILLING":
        r = np.where(mol.numbers == 1, r * h_scale, r)
    if radii is not None:
        r = np.asarray(radii, dtype=np.float64)

    objects: List[bpy.types.Object] = []
    if colors is not None:
        groups = {"all": idx}
    else:
        groups = {}
        for i in idx:
            sym = elements.symbol(int(mol.numbers[i]))
            groups.setdefault(sym, []).append(i)
        groups = {k: np.array(v) for k, v in groups.items()}

    for key, members in groups.items():
        members = np.asarray(members)
        if members.size == 0:
            continue
        nv = base_v.shape[0]
        verts = (base_v[None, :, :] * r[members][:, None, None]
                 + mol.coords[members][:, None, :]).reshape(-1, 3)
        offs = (np.arange(members.size) * nv)[:, None, None]
        faces = (base_f[None, :, :] + offs).reshape(-1, 3)
        me = _fast_mesh("%satom_%s%s" % ("QCR_", key, name_suffix), verts, faces)
        obj = bpy.data.objects.new(ATOM_PREFIX + key + name_suffix, me)
        link(obj, coll)

        if colors is not None:
            per_vert = np.repeat(np.asarray(colors)[members], nv, axis=0)
            materials.set_vertex_colors(me, per_vert[:, :3])
            me.materials.append(materials.vertex_color_material(
                "atoms_by_value", "SOLID"))
        else:
            z = int(mol.numbers[members[0]])
            mat = materials.element_material(
                key, elements.palette_color(z, palette),
                background=background, palette=palette,
                style=getattr(settings, "material_style", "PLASTIC"),
                roughness=_roughness_override(settings),
                alpha=float(getattr(settings, "atom_opacity", 1.0)),
                max_luma=float(getattr(settings, "max_atom_brightness", 0.90)))
            me.materials.append(mat)
        if settings.shade_smooth if hasattr(settings, "shade_smooth") else True:
            _shade_smooth(obj)
        obj["qcr_atom_indices"] = members.tolist()
        objects.append(obj)
    return objects


def _shade_smooth(obj: bpy.types.Object) -> None:
    me = obj.data
    if not isinstance(me, bpy.types.Mesh) or not me.polygons:
        return
    smooth = np.ones(len(me.polygons), dtype=bool)
    me.polygons.foreach_set("use_smooth", smooth)
    me.update()


def build_bonds(mol: geometry.Molecule, bonds: Sequence[geometry.Bond],
                settings, coll: bpy.types.Collection,
                name_suffix: str = "",
                background: str = "WHITE",
                palette: str = "jmol") -> List[bpy.types.Object]:
    """Cylinders for every bond, split by half so each end takes its atom's
    colour, with multiple cylinders for higher bond orders."""
    if not bonds:
        return []
    show_h = settings.show_hydrogens
    sides = int(settings.bond_sides)
    radius = float(settings.licorice_radius if settings.style == "LICORICE"
                   else settings.bond_radius)
    split = bool(settings.split_bond_colors) and settings.style != "LICORICE"
    orders = bool(settings.show_bond_orders)
    offset = float(settings.double_bond_offset)

    cyl_v, cyl_f = _cylinder(sides, caps=True)
    quad_faces = [f for f in cyl_f if len(f) == 4]
    cap_faces = [f for f in cyl_f if len(f) != 4]

    # accumulate per material key
    buckets: Dict[str, Dict[str, list]] = {}

    def emit(key: str, p0: np.ndarray, p1: np.ndarray, rad: float,
             dashed: bool) -> None:
        segs = [(p0, p1)]
        if dashed:
            segs = _dash_segments(p0, p1, rad)
        b = buckets.setdefault(key, {"verts": [], "faces": [], "n": 0})
        for a, c in segs:
            d = c - a
            length = float(np.linalg.norm(d))
            if length < 1e-6:
                continue
            m = _align_z(d)
            local = cyl_v.copy()
            local[:, 0] *= rad
            local[:, 1] *= rad
            local[:, 2] *= length
            world = local @ m.T + a
            base = b["n"]
            b["verts"].append(world)
            for f in quad_faces:
                b["faces"].append(tuple(i + base for i in f))
            for f in cap_faces:
                b["faces"].append(tuple(i + base for i in f))
            b["n"] += cyl_v.shape[0]

    for bond in bonds:
        i, j = bond.i, bond.j
        if not show_h and (mol.numbers[i] == 1 or mol.numbers[j] == 1):
            continue
        a, c = mol.coords[i], mol.coords[j]
        axis = c - a
        n_cyl = 1
        if orders:
            n_cyl = {geometry.BOND_DOUBLE: 2, geometry.BOND_TRIPLE: 3}.get(
                bond.kind, 1)
        dashed = orders and settings.dash_coordination and \
            bond.kind == geometry.BOND_COORDINATION
        perp = _perpendicular(axis)
        shifts = _multi_offsets(n_cyl, offset)
        for s in shifts:
            off = perp * s
            a2, c2 = a + off, c + off
            if split:
                mid = 0.5 * (a2 + c2)
                emit(elements.symbol(int(mol.numbers[i])), a2, mid, radius, dashed)
                emit(elements.symbol(int(mol.numbers[j])), mid, c2, radius, dashed)
            else:
                emit("bond", a2, c2, radius, dashed)

    objects: List[bpy.types.Object] = []
    for key, b in buckets.items():
        if not b["verts"]:
            continue
        verts = np.concatenate(b["verts"], axis=0)
        me = _mesh_from_arrays("QCR_bond_%s%s" % (key, name_suffix), verts,
                               b["faces"])
        obj = bpy.data.objects.new(BOND_PREFIX + key + name_suffix, me)
        link(obj, coll)
        if key == "bond":
            mat = materials.structure_material(
                "bond_generic_%s" % getattr(settings, "material_style",
                                            "PLASTIC").lower(),
                (0.55, 0.55, 0.58),
                style=getattr(settings, "material_style", "PLASTIC"),
                alpha=float(getattr(settings, "atom_opacity", 1.0)),
                roughness=_roughness_override(settings), rebuild=False)
        else:
            mat = materials.element_material(
                key, elements.palette_color(elements.atomic_number(key), palette),
                background=background, palette=palette,
                style=getattr(settings, "material_style", "PLASTIC"),
                roughness=_roughness_override(settings),
                alpha=float(getattr(settings, "atom_opacity", 1.0)),
                max_luma=float(getattr(settings, "max_atom_brightness", 0.90)))
        me.materials.append(mat)
        _shade_smooth(obj)
        objects.append(obj)
    return objects


def _align_z(direction: np.ndarray) -> np.ndarray:
    """Rotation matrix taking +Z onto ``direction``."""
    d = np.asarray(direction, dtype=np.float64)
    n = np.linalg.norm(d)
    if n < 1e-12:
        return np.eye(3)
    z = d / n
    ref = np.array([0.0, 0.0, 1.0])
    if abs(float(z @ ref)) > 0.9999:
        ref = np.array([1.0, 0.0, 0.0])
    x = np.cross(ref, z)
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    return np.stack([x, y, z], axis=1)


def _perpendicular(axis: np.ndarray) -> np.ndarray:
    a = np.asarray(axis, dtype=np.float64)
    n = np.linalg.norm(a)
    if n < 1e-12:
        return np.array([1.0, 0.0, 0.0])
    a = a / n
    ref = np.array([0.0, 0.0, 1.0])
    if abs(float(a @ ref)) > 0.9:
        ref = np.array([0.0, 1.0, 0.0])
    p = np.cross(a, ref)
    return p / np.linalg.norm(p)


def _multi_offsets(n: int, spacing: float) -> List[float]:
    if n <= 1:
        return [0.0]
    half = (n - 1) * 0.5
    return [(k - half) * spacing for k in range(n)]


def _dash_segments(p0: np.ndarray, p1: np.ndarray, radius: float,
                   dash: float = 0.22, gap: float = 0.16
                   ) -> List[Tuple[np.ndarray, np.ndarray]]:
    d = p1 - p0
    length = float(np.linalg.norm(d))
    if length < 1e-6:
        return []
    u = d / length
    segs = []
    t = 0.0
    while t < length:
        t2 = min(length, t + dash)
        segs.append((p0 + u * t, p0 + u * t2))
        t = t2 + gap
    return segs


# ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------
def build_labels(mol: geometry.Molecule, coll: bpy.types.Collection,
                 texts: Sequence[str], indices: Sequence[int],
                 size: float = 0.35, color=(0.05, 0.05, 0.05),
                 offset: float = 0.45,
                 name_suffix: str = "",
                 colors: Optional[Sequence[Sequence[float]]] = None,
                 radii: Optional[Sequence[float]] = None,
                 placement: str = "ABOVE") -> List[bpy.types.Object]:
    """Billboard text objects that always face the camera.

    ``placement="ON_ATOM"`` writes the label across the sphere itself, the way
    Chemcraft and GaussView do.  The final offset toward the viewer cannot be
    applied yet -- the camera does not exist until the scene is finalised -- so
    each label stores its anchor and radius and
    :func:`place_labels_toward_camera` finishes the job afterwards.
    """
    objs: List[bpy.types.Object] = []
    shared = materials.emission_material("label", color, strength=1.0)
    for k, (text, i) in enumerate(zip(texts, indices)):
        if not text:
            continue
        cu = bpy.data.curves.new("QCR_label_%d%s" % (i, name_suffix), type="FONT")
        cu.body = str(text)
        cu.size = float(size)
        cu.align_x = "CENTER"
        cu.align_y = "CENTER"
        obj = bpy.data.objects.new(LABEL_PREFIX + str(i) + name_suffix, cu)
        anchor = np.asarray(mol.coords[i], dtype=np.float64)
        radius = float(radii[k]) if radii is not None else 0.0
        if placement == "ON_ATOM":
            obj.location = tuple(anchor)
        else:
            obj.location = tuple(anchor + np.array([0.0, 0.0, offset]))
        if colors is not None:
            c = colors[k]
            cu.materials.append(materials.emission_material(
                "label_%02x%02x%02x" % tuple(int(255 * v) for v in c[:3]), c))
        else:
            cu.materials.append(shared)
        link(obj, coll)
        obj["qcr_label_anchor"] = [float(v) for v in anchor]
        obj["qcr_label_radius"] = radius
        obj["qcr_label_placement"] = placement
        obj["qcr_label_offset"] = float(offset)
        objs.append(obj)
    return objs


def place_labels_toward_camera(scene: Optional[bpy.types.Scene] = None,
                               clearance: float = 1.06) -> int:
    """Lift every label off its atom toward the viewer and make it face front.

    Called after the camera is framed.  Without the lift, a label centred on a
    sphere is buried inside it and never appears in the render.
    """
    scene = scene or bpy.context.scene
    cam = scene.camera
    if cam is None:
        return 0
    # +Z of the camera points back toward the viewer (it looks along -Z).
    toward_viewer = np.array(
        (cam.matrix_world.to_quaternion() @ Vector((0.0, 0.0, 1.0))).normalized())
    n = 0
    for obj in scene.objects:
        anchor = obj.get("qcr_label_anchor")
        if anchor is None:
            continue
        a = np.array(list(anchor), dtype=np.float64)
        radius = float(obj.get("qcr_label_radius", 0.0) or 0.0)
        if obj.get("qcr_label_placement") == "ON_ATOM":
            obj.location = tuple(a + toward_viewer * (radius * clearance + 0.01))
        else:
            up = float(obj.get("qcr_label_offset", 0.45) or 0.45)
            obj.location = tuple(a + np.array([0.0, 0.0, up])
                                 + toward_viewer * (radius + 0.01))
        for con in list(obj.constraints):
            obj.constraints.remove(con)
        con = obj.constraints.new("TRACK_TO")
        con.track_axis = "TRACK_Z"
        con.up_axis = "UP_Y"
        con.target = cam
        n += 1
    return n


def label_texts(mol: geometry.Molecule, indices: Sequence[int],
                mode: str = "ELEMENT") -> List[str]:
    """Element symbols, symbol+number or bare numbers, for the chosen atoms."""
    out: List[str] = []
    for i in indices:
        sym = elements.symbol(int(mol.numbers[i]))
        if mode == "INDEX":
            out.append(str(i + 1))
        elif mode == "ELEMENT_INDEX":
            out.append("%s%d" % (sym, i + 1))
        else:
            out.append(sym)
    return out


def contrast_color(rgb: Sequence[float]) -> Tuple[float, float, float]:
    """Black or white, whichever is readable on ``rgb``."""
    luma = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
    return (0.02, 0.02, 0.02) if luma > 0.55 else (1.0, 1.0, 1.0)


def atom_display_radii(mol: geometry.Molecule, settings) -> np.ndarray:
    """The sphere radii ``build_atoms`` will use, for label placement."""
    style = settings.style
    if style == "SPACE_FILLING":
        r = np.array([elements.vdw_radius(int(z)) for z in mol.numbers])
        return r * min(1.0, float(settings.atom_scale) * 3.0)
    if style == "LICORICE":
        return np.full(mol.natoms, float(settings.licorice_radius))
    if style == "WIREFRAME":
        return np.full(mol.natoms, float(settings.bond_radius))
    r = np.array([elements.covalent_radius(int(z)) for z in mol.numbers])
    r = r * float(settings.atom_scale)
    h_scale = float(getattr(settings, "hydrogen_scale", 1.0))
    if h_scale != 1.0:
        r = np.where(mol.numbers == 1, r * h_scale, r)
    return r


def parse_label_filter(spec: str, mol: geometry.Molecule) -> List[int]:
    """Interpret ``"Pd, S, 12"`` as atom indices to label."""
    spec = (spec or "").strip()
    if not spec:
        return list(range(mol.natoms))
    wanted_symbols = set()
    wanted_indices = set()
    for tok in spec.replace(";", ",").split(","):
        tok = tok.strip()
        if not tok:
            continue
        if tok.isdigit():
            k = int(tok) - 1
            if 0 <= k < mol.natoms:
                wanted_indices.add(k)
        else:
            wanted_symbols.add(tok.capitalize())
    out = sorted(wanted_indices)
    if wanted_symbols:
        for i, z in enumerate(mol.numbers):
            if elements.symbol(int(z)) in wanted_symbols:
                out.append(i)
    return sorted(set(out))


# ---------------------------------------------------------------------------
# Top-level entry point
# ---------------------------------------------------------------------------
def build(mol: geometry.Molecule, settings, coll: Optional[bpy.types.Collection] = None,
          bonds: Optional[Sequence[geometry.Bond]] = None,
          atom_colors: Optional[np.ndarray] = None,
          labels: Optional[Sequence[str]] = None,
          label_indices: Optional[Sequence[int]] = None,
          name_suffix: str = "",
          clear: bool = True,
          background: str = "WHITE") -> Dict[str, object]:
    palette = getattr(settings, "palette", "jmol")
    """Build the whole structure and return a summary for the manifest."""
    coll = coll or get_collection()
    if clear:
        clear_collection(coll.name)

    if bonds is None:
        bs = geometry.BondSettings()
        bs.tolerance = settings.tolerance
        bs.metal_tolerance = settings.metal_tolerance
        bs.hydrogen_tolerance = settings.hydrogen_tolerance
        bs.metal_needs_donor = settings.metal_needs_donor
        bs.max_metal_coordination = settings.max_metal_coordination
        bs.mayer_threshold = settings.mayer_threshold
        bs.use_mayer = settings.use_mayer
        mayer = mol.properties.get("mayer_bond_orders")
        bonds = geometry.perceive_bonds(mol, bs, mayer if settings.use_mayer else None)
        if settings.bond_edits:
            bonds = geometry.apply_bond_edits(mol, list(bonds), settings.bond_edits)

    atoms = build_atoms(mol, settings, coll, colors=atom_colors,
                        name_suffix=name_suffix, background=background,
                        palette=palette)
    bond_objs = build_bonds(mol, bonds, settings, coll,
                            name_suffix=name_suffix, background=background,
                            palette=palette)

    radii_all = atom_display_radii(mol, settings)
    label_objs: List[bpy.types.Object] = []

    if labels is not None and label_indices is not None:
        # Value labels (charges, Fukui indices) supplied by the caller.
        label_objs = build_labels(
            mol, coll, labels, label_indices,
            size=getattr(settings, "label_size", 0.35),
            name_suffix=name_suffix,
            radii=[radii_all[i] for i in label_indices],
            placement="ABOVE")
    elif getattr(settings, "show_labels", False):
        # Element labels drawn on the atoms themselves.
        chosen = parse_label_filter(getattr(settings, "label_elements", ""), mol)
        if not settings.show_hydrogens:
            chosen = [i for i in chosen if mol.numbers[i] != 1]
        if getattr(settings, "hide_hydrogen_labels", False):
            chosen = [i for i in chosen if mol.numbers[i] != 1]
        texts = label_texts(mol, chosen,
                            getattr(settings, "label_mode", "ELEMENT"))
        if getattr(settings, "label_color_mode", "AUTO") == "AUTO":
            cols = [contrast_color(
                materials.adjust_for_background(
                    elements.palette_color(int(mol.numbers[i]), palette),
                    background,
                    float(getattr(settings, "max_atom_brightness", 0.90))))
                for i in chosen]
        else:
            fixed = tuple(getattr(settings, "label_color", (0.05, 0.05, 0.05)))
            cols = [fixed] * len(chosen)
        label_objs = build_labels(
            mol, coll, texts, chosen,
            size=getattr(settings, "atom_label_size", 0.30),
            name_suffix=name_suffix, colors=cols,
            radii=[radii_all[i] for i in chosen],
            placement=getattr(settings, "label_placement", "ON_ATOM"))

    kinds: Dict[str, int] = {}
    for b in bonds:
        kinds[b.kind] = kinds.get(b.kind, 0) + 1
    return {
        "palette": palette,
        "material_style": getattr(settings, "material_style", "PLASTIC"),
        "n_labels": len(label_objs),
        "hydrogen_scale": float(getattr(settings, "hydrogen_scale", 1.0)),
        "n_atoms": mol.natoms,
        "n_bonds": len(bonds),
        "bond_kinds": kinds,
        "bond_source": bonds[0].source if bonds else "none",
        "objects": [o.name for o in atoms + bond_objs + label_objs],
        "style": settings.style,
        "hydrogens_shown": bool(settings.show_hydrogens),
        "bonds": [b.as_dict() for b in bonds],
    }
