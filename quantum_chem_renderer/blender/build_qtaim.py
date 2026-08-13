"""QTAIM critical points, bond paths and their legend.

Blender only renders what an established topology code produced.  Nothing here
searches for critical points or integrates gradient paths; that is Multiwfn's
(or AIMAll's) job, and reimplementing it unvalidated inside a renderer would
be the wrong kind of ambition.

Two path sources are distinguished and never conflated:

``traced``  gradient paths exported by Multiwfn -- the real thing.
``proxy``   a quadratic Bezier through the bond critical point.  Drawn only
            when asked for, tagged on the object, and named as a proxy in the
            legend and the manifest.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import bpy
import numpy as np

from ..qcr import colormaps, elements
from ..qcr import multiwfn_out as mw
from . import materials
from .build_structure import (_fast_mesh, _icosphere, _shade_smooth,
                              clear_collection, get_collection, link)

COLLECTION = "QCR QTAIM"

#: Distinct symbols per critical-point type, so a greyscale print still
#: distinguishes them.
CP_SHAPE = {
    mw.CP_NUCLEAR: "sphere",
    mw.CP_BOND: "sphere",
    mw.CP_RING: "cube",
    mw.CP_CAGE: "octahedron",
}


def _cube_mesh() -> Tuple[np.ndarray, np.ndarray]:
    v = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
                  (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)],
                 dtype=np.float64) * 0.62
    f = np.array([(0, 1, 2), (0, 2, 3), (4, 6, 5), (4, 7, 6),
                  (0, 4, 5), (0, 5, 1), (1, 5, 6), (1, 6, 2),
                  (2, 6, 7), (2, 7, 3), (3, 7, 4), (3, 4, 0)], dtype=np.int64)
    return v, f


def _octahedron_mesh() -> Tuple[np.ndarray, np.ndarray]:
    v = np.array([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
                  (0, 0, 1), (0, 0, -1)], dtype=np.float64)
    f = np.array([(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4),
                  (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)], dtype=np.int64)
    return v, f


def _template(shape: str) -> Tuple[np.ndarray, np.ndarray]:
    if shape == "cube":
        return _cube_mesh()
    if shape == "octahedron":
        return _octahedron_mesh()
    return _icosphere(2)


def build_critical_points(points: Sequence[mw.CriticalPoint], cp_type: str,
                          radius: float, color: Sequence[float],
                          coll: bpy.types.Collection,
                          values: Optional[np.ndarray] = None,
                          cmap: str = "viridis",
                          vmin: float = 0.0, vmax: float = 1.0,
                          name_suffix: str = "") -> Optional[bpy.types.Object]:
    if not points:
        return None
    base_v, base_f = _template(CP_SHAPE.get(cp_type, "sphere"))
    nv = base_v.shape[0]
    pos = np.array([p.position for p in points])
    verts = (base_v[None, :, :] * radius + pos[:, None, :]).reshape(-1, 3)
    offs = (np.arange(len(points)) * nv)[:, None, None]
    faces = (base_f[None, :, :] + offs).reshape(-1, 3)

    label = cp_type.replace("(", "").replace(")", "").replace(",", "")
    name = "QCR_cp_%s%s" % (label, name_suffix)
    me = _fast_mesh(name, verts, faces)
    obj = bpy.data.objects.new(name, me)
    link(obj, coll)

    if values is not None:
        rgb = colormaps.map_values(values, vmin, vmax, cmap)
        per_vert = np.repeat(rgb, nv, axis=0)
        materials.set_vertex_colors(me, per_vert)
        materials.set_value_attribute(me, np.repeat(values, nv))
        me.materials.append(materials.vertex_color_material("cp_by_value"))
    else:
        me.materials.append(materials.solid_material(
            "cp_%s" % label, color, roughness=0.35))
    _shade_smooth(obj)
    obj["qcr_cp_type"] = cp_type
    obj["qcr_cp_count"] = len(points)
    return obj


def build_paths(paths: Sequence[np.ndarray], radius: float,
                color: Sequence[float], coll: bpy.types.Collection,
                traced: bool = True, name_suffix: str = ""
                ) -> Optional[bpy.types.Object]:
    """Bond paths as bevelled curves -- smooth and cheap for many paths."""
    valid = [np.asarray(p, dtype=np.float64) for p in paths
             if p is not None and len(p) >= 2]
    if not valid:
        return None
    kind = "traced" if traced else "proxy"
    name = "QCR_bondpaths_%s%s" % (kind, name_suffix)
    cu = bpy.data.curves.new(name, type="CURVE")
    cu.dimensions = "3D"
    cu.bevel_depth = float(radius)
    cu.bevel_resolution = 3
    cu.use_fill_caps = True
    cu.resolution_u = 3
    for pts in valid:
        spline = cu.splines.new("POLY")
        spline.points.add(len(pts) - 1)
        flat = np.concatenate([pts, np.ones((len(pts), 1))], axis=1)
        spline.points.foreach_set("co", flat.astype(np.float32).ravel())
    obj = bpy.data.objects.new(name, cu)
    link(obj, coll)
    cu.materials.append(materials.solid_material(
        "bondpath_%s" % kind, color, roughness=0.5))
    obj["qcr_paths_traced"] = bool(traced)
    obj["qcr_path_count"] = len(valid)
    return obj


def build(collection_points: mw.CPCollection, settings, molecule,
          coll: Optional[bpy.types.Collection] = None,
          name_suffix: str = "", clear: bool = True) -> Dict[str, object]:
    """Build every requested critical-point type and the bond paths."""
    coll = coll or get_collection(COLLECTION)
    if clear:
        clear_collection(coll.name)

    counts = collection_points.counts()
    ph_value, ph_ok, ph_msg = collection_points.poincare_hopf()
    meta: Dict[str, object] = {
        "source": collection_points.source,
        "counts": counts,
        "poincare_hopf": {"value": ph_value, "satisfied": ph_ok,
                          "message": ph_msg},
        "objects": [],
        "legend": [],
    }

    wanted = []
    if settings.show_ncp:
        wanted.append((mw.CP_NUCLEAR, settings.color_ncp))
    if settings.show_bcp:
        wanted.append((mw.CP_BOND, settings.color_bcp))
    if settings.show_rcp:
        wanted.append((mw.CP_RING, settings.color_rcp))
    if settings.show_ccp:
        wanted.append((mw.CP_CAGE, settings.color_ccp))

    prop = settings.property_name
    all_vals: List[float] = []
    if settings.color_by_property:
        for cp in collection_points.points:
            v = cp.properties.get(prop)
            if v is not None:
                all_vals.append(v)
    vmin = float(np.percentile(all_vals, 2)) if all_vals else 0.0
    vmax = float(np.percentile(all_vals, 98)) if all_vals else 1.0

    for cp_type, color in wanted:
        pts = collection_points.by_type(cp_type)
        if settings.metal_only and cp_type == mw.CP_BOND and molecule is not None:
            metals = set(molecule.metal_indices())
            pts = [p for p in pts if p.atoms and (p.atoms[0] in metals
                                                  or p.atoms[1] in metals)]
        if not pts:
            continue
        values = None
        if settings.color_by_property:
            values = np.array([p.properties.get(prop, np.nan) for p in pts])
            if not np.isfinite(values).any():
                values = None
        obj = build_critical_points(pts, cp_type, settings.cp_radius, color,
                                    coll, values, settings.colormap, vmin, vmax,
                                    name_suffix)
        if obj is not None:
            meta["objects"].append(obj.name)
            meta["legend"].append({
                "type": cp_type, "label": mw.CP_LABEL[cp_type],
                "count": len(pts),
                "color": [float(c) for c in color],
                "shape": CP_SHAPE.get(cp_type, "sphere")})

    # -- paths ------------------------------------------------------------
    if settings.show_paths:
        traced = list(collection_points.paths)
        if traced:
            obj = build_paths(traced, settings.path_radius, settings.color_path,
                              coll, traced=True, name_suffix=name_suffix)
            if obj is not None:
                meta["objects"].append(obj.name)
                meta["paths"] = {"kind": "traced", "count": len(traced),
                                 "source": collection_points.path_meta}
                meta["legend"].append({"type": "path", "label": "Bond path (traced)",
                                       "color": [float(c) for c in settings.color_path]})
        elif settings.allow_path_proxy and molecule is not None:
            proxies = []
            for cp in collection_points.by_type(mw.CP_BOND):
                if settings.metal_only:
                    metals = set(molecule.metal_indices())
                    if not (cp.atoms and (cp.atoms[0] in metals
                                          or cp.atoms[1] in metals)):
                        continue
                p = mw.bond_path_proxy(cp, molecule.coords)
                if p is not None:
                    proxies.append(p)
            if proxies:
                obj = build_paths(proxies, settings.path_radius,
                                  settings.color_path, coll, traced=False,
                                  name_suffix=name_suffix)
                if obj is not None:
                    meta["objects"].append(obj.name)
                    meta["paths"] = {
                        "kind": "proxy", "count": len(proxies),
                        "note": "Quadratic Bezier through each bond critical "
                                "point. NOT a traced gradient path."}
                    meta["legend"].append({
                        "type": "path",
                        "label": "Bond-path proxy (not traced)",
                        "color": [float(c) for c in settings.color_path]})
        else:
            meta["paths"] = {"kind": "none",
                             "note": "No traced paths were exported and path "
                                     "proxies are disabled."}

    # -- labels -----------------------------------------------------------
    if settings.label_bcps:
        labels, positions = [], []
        for cp in collection_points.by_type(mw.CP_BOND):
            v = cp.properties.get(prop)
            if v is None:
                continue
            labels.append(settings.label_format % v)
            positions.append(cp.position)
        if labels:
            meta["labels"] = len(labels)
            _build_point_labels(labels, positions, coll, name_suffix)

    if settings.color_by_property:
        meta["colored_by"] = {"property": prop, "range": [vmin, vmax],
                              "colormap": settings.colormap}
    return meta


def _build_point_labels(texts: Sequence[str], positions: Sequence[np.ndarray],
                        coll: bpy.types.Collection, name_suffix: str = "",
                        size: float = 0.22) -> List[bpy.types.Object]:
    objs = []
    mat = materials.emission_material("cp_label", (0.08, 0.08, 0.08))
    cam = bpy.context.scene.camera
    for k, (text, pos) in enumerate(zip(texts, positions)):
        cu = bpy.data.curves.new("QCR_cplabel_%d%s" % (k, name_suffix),
                                 type="FONT")
        cu.body = text
        cu.size = size
        cu.align_x = "CENTER"
        cu.align_y = "CENTER"
        obj = bpy.data.objects.new("QCR_cplabel_%d%s" % (k, name_suffix), cu)
        obj.location = tuple(np.asarray(pos) + np.array([0.0, 0.0, 0.18]))
        cu.materials.append(mat)
        link(obj, coll)
        if cam is not None:
            con = obj.constraints.new("TRACK_TO")
            con.track_axis = "TRACK_Z"
            con.up_axis = "UP_Y"
            con.target = cam
        objs.append(obj)
    return objs


def properties_table(collection_points: mw.CPCollection,
                     molecule, top: int = 0) -> List[Dict[str, object]]:
    """Rows for the UI list and for CSV export."""
    labels = ["%s%d" % (elements.symbol(int(z)), i + 1)
              for i, z in enumerate(molecule.numbers)] if molecule else []
    rows = []
    for cp in collection_points.by_type(mw.CP_BOND):
        row: Dict[str, object] = {
            "index": cp.index,
            "atom_a": labels[cp.atoms[0]] if cp.atoms and labels else "",
            "atom_b": labels[cp.atoms[1]] if cp.atoms and labels else "",
            "rho": cp.rho, "laplacian": cp.laplacian,
            "ellipticity": cp.ellipticity,
            "energy_density": cp.energy_density,
            "character": cp.character(),
        }
        if cp.atoms and molecule is not None:
            row["distance_ang"] = float(np.linalg.norm(
                molecule.coords[cp.atoms[0]] - molecule.coords[cp.atoms[1]]))
        rows.append(row)
    rows.sort(key=lambda r: -(r["rho"] or 0.0))
    return rows[:top] if top else rows
