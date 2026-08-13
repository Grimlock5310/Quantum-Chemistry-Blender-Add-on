"""Turn extracted isosurfaces into Blender objects."""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import bpy
import numpy as np

from ..qcr import colormaps, grids as qgrids
from ..qcr import isosurface as qiso
from ..qcr.cube import Grid
from . import materials
from .build_structure import get_collection, link

COLLECTION = "QCR Surfaces"
SURFACE_PREFIX = "QCR_surface_"


def mesh_to_object(mesh: qiso.Mesh, name: str,
                   coll: Optional[bpy.types.Collection] = None,
                   shade_smooth: bool = True) -> Optional[bpy.types.Object]:
    """Create a Blender object from a :class:`qcr.isosurface.Mesh`."""
    if mesh.is_empty():
        return None
    coll = coll or get_collection(COLLECTION)
    me = bpy.data.meshes.new(name)
    nv = mesh.nverts
    nf = mesh.nfaces
    me.vertices.add(nv)
    me.vertices.foreach_set("co", np.ascontiguousarray(
        mesh.vertices, dtype=np.float32).ravel())
    loops = np.ascontiguousarray(mesh.faces, dtype=np.int32).ravel()
    me.loops.add(loops.size)
    me.loops.foreach_set("vertex_index", loops)
    me.polygons.add(nf)
    me.polygons.foreach_set("loop_start",
                            np.arange(0, loops.size, 3, dtype=np.int32))
    me.polygons.foreach_set("loop_total", np.full(nf, 3, dtype=np.int32))
    me.update(calc_edges=True)
    me.validate(verbose=False)

    if shade_smooth and len(me.polygons):
        me.polygons.foreach_set("use_smooth", np.ones(len(me.polygons), dtype=bool))
        me.update()

    obj = bpy.data.objects.new(name, me)
    link(obj, coll)
    obj["qcr_isovalue"] = float(mesh.meta.get("level", 0.0))
    obj["qcr_negative"] = bool(mesh.meta.get("negative", False))
    obj["qcr_faces"] = nf
    obj["qcr_vertices"] = nv
    return obj


def extract_and_build(grid: Grid, isovalue: float, name: str, settings,
                      color: Sequence[float], negative: bool = False,
                      coll: Optional[bpy.types.Collection] = None,
                      opacity: float = 1.0,
                      crop_points: Optional[np.ndarray] = None
                      ) -> Tuple[Optional[bpy.types.Object], Dict[str, object]]:
    """Full path from grid to shaded object for a single-phase isosurface."""
    work, info = _prepare_grid(grid, settings, crop_points)
    mesh = qiso.extract_isosurface(work, isovalue, negative=negative)
    meta: Dict[str, object] = dict(info)
    meta.update({"isovalue": float(isovalue), "negative": bool(negative)})

    if mesh.is_empty():
        meta["empty"] = True
        meta["reason"] = (
            "No isosurface at %g. The field range is %.4g to %.4g -- the "
            "isovalue is outside it." % (isovalue, work.data.min(), work.data.max()))
        return None, meta

    mesh = _postprocess(mesh, settings)
    obj = mesh_to_object(mesh, name, coll, settings.shade_smooth)
    if obj is None:
        return None, meta
    style = settings.material
    mat = materials.surface_material(name, color, style, opacity)
    obj.data.materials.append(mat)
    meta.update({"n_vertices": mesh.nverts, "n_faces": mesh.nfaces,
                 "enclosed_volume_ang3": round(mesh.signed_volume(), 4),
                 "surface_area_ang2": round(mesh.area(), 4),
                 "watertight": mesh.check_watertight(),
                 "material": style, "opacity": float(opacity),
                 "color": [float(c) for c in color]})
    return obj, meta


def extract_mapped(surface_grid: Grid, isovalue: float, value_grid: Grid,
                   name: str, settings, cmap: str, vmin: float, vmax: float,
                   coll: Optional[bpy.types.Collection] = None,
                   opacity: float = 1.0,
                   crop_points: Optional[np.ndarray] = None,
                   sample_mode: str = "nearest"
                   ) -> Tuple[Optional[bpy.types.Object], Dict[str, object]]:
    """Isosurface of one field, coloured by a second field sampled at its
    vertices.

    This is the ESP-on-density construction and the NCI construction.  It is
    *not* an isosurface of the second field, which is a different object
    entirely and is a common way to publish a misleading MEP figure.
    """
    work, info = _prepare_grid(surface_grid, settings, crop_points)
    mesh = qiso.extract_isosurface(work, isovalue)
    meta: Dict[str, object] = dict(info)
    meta.update({"isovalue": float(isovalue), "colormap": cmap,
                 "range": [float(vmin), float(vmax)]})
    if mesh.is_empty():
        meta["empty"] = True
        meta["reason"] = (
            "No isosurface at %g; the density range on this grid is %.4g to "
            "%.4g." % (isovalue, work.data.min(), work.data.max()))
        return None, meta

    mesh = _postprocess(mesh, settings)
    values = value_grid.interpolate(mesh.vertices, mode=sample_mode)
    rgb = colormaps.map_values(values, vmin, vmax, cmap)

    obj = mesh_to_object(mesh, name, coll, settings.shade_smooth)
    if obj is None:
        return None, meta
    materials.set_vertex_colors(obj.data, rgb, alpha=opacity)
    materials.set_value_attribute(obj.data, values)
    mat = materials.vertex_color_material(name, settings.material, opacity)
    obj.data.materials.append(mat)

    finite = values[np.isfinite(values)]
    meta.update({
        "n_vertices": mesh.nverts, "n_faces": mesh.nfaces,
        "surface_area_ang2": round(mesh.area(), 4),
        "enclosed_volume_ang3": round(mesh.signed_volume(), 4),
        "mapped_value_min": float(finite.min()) if finite.size else None,
        "mapped_value_max": float(finite.max()) if finite.size else None,
        "clamped_low": int((values < vmin).sum()),
        "clamped_high": int((values > vmax).sum()),
        "sampling": "trilinear interpolation at surface vertices",
    })
    return obj, meta


def build_phase_pair(grid: Grid, name: str, settings,
                     coll: Optional[bpy.types.Collection] = None,
                     crop_points: Optional[np.ndarray] = None
                     ) -> Tuple[List[bpy.types.Object], Dict[str, object]]:
    """Positive and negative lobes of a signed field (orbitals, Fukui, spin)."""
    coll = coll or get_collection(COLLECTION)
    iso_pos = float(settings.isovalue)
    iso_neg = iso_pos if settings.link_phases else float(settings.isovalue_negative)
    if settings.auto_isovalue:
        iso_pos = grid.percentile_isovalue(settings.auto_fraction)
        iso_neg = iso_pos

    preset = colormaps.PHASE_COLORS.get(settings.phase_preset,
                                        colormaps.PHASE_COLORS["classic"])
    pos_color = (tuple(settings.color_positive)
                 if settings.phase_preset == "classic"
                 and tuple(settings.color_positive) != (0.0, 0.0, 0.0)
                 else preset["positive"])
    neg_color = (tuple(settings.color_negative)
                 if settings.phase_preset == "classic"
                 and tuple(settings.color_negative) != (0.0, 0.0, 0.0)
                 else preset["negative"])
    if settings.phase_preset != "classic":
        pos_color, neg_color = preset["positive"], preset["negative"]

    objs: List[bpy.types.Object] = []
    meta: Dict[str, object] = {"phases": {}}
    if settings.show_positive:
        o, m = extract_and_build(grid, iso_pos, name + "_pos", settings,
                                 pos_color, negative=False, coll=coll,
                                 opacity=settings.opacity_positive,
                                 crop_points=crop_points)
        meta["phases"]["positive"] = m
        if o is not None:
            objs.append(o)
    if settings.show_negative:
        o, m = extract_and_build(grid, iso_neg, name + "_neg", settings,
                                 neg_color, negative=True, coll=coll,
                                 opacity=settings.opacity_negative,
                                 crop_points=crop_points)
        meta["phases"]["negative"] = m
        if o is not None:
            objs.append(o)
    meta.update({"isovalue_positive": iso_pos, "isovalue_negative": iso_neg,
                 "linked": bool(settings.link_phases),
                 "auto_isovalue": bool(settings.auto_isovalue)})
    return objs, meta


def _prepare_grid(grid: Grid, settings, crop_points: Optional[np.ndarray]
                  ) -> Tuple[Grid, Dict[str, object]]:
    """Crop and (for previews) decimate before extraction."""
    info: Dict[str, object] = {"original_shape": tuple(int(x) for x in grid.shape)}
    work = grid
    if crop_points is not None and getattr(settings, "crop_margin", 0.0) > 0:
        work, crop = qgrids.crop_to_points(work, crop_points, settings.crop_margin)
        if crop:
            info["cropped_to"] = crop
    factor = 1
    if getattr(settings, "resolution", "FULL") == "PREVIEW":
        factor = qgrids.auto_preview_factor(work)
        if factor > 1:
            work = qgrids.downsample(work, factor)
    info["preview_factor"] = factor
    info["extraction_shape"] = tuple(int(x) for x in work.shape)
    info["resolution_mode"] = getattr(settings, "resolution", "FULL")
    return work, info


def _postprocess(mesh: qiso.Mesh, settings) -> qiso.Mesh:
    if getattr(settings, "prune_specks", False):
        mesh = qiso.largest_components(mesh, int(settings.min_component_faces))
    smoothing = int(getattr(settings, "smoothing", 0))
    if smoothing > 0:
        mesh = qiso.smooth_taubin(mesh, iterations=smoothing)
    return mesh


def resolve_range(values: np.ndarray, auto: bool, vmin: float, vmax: float,
                  symmetric: bool = True, percentile: float = 98.0
                  ) -> Tuple[float, float]:
    """Colour range honouring the auto/locked settings."""
    if not auto:
        return float(vmin), float(vmax)
    v = np.asarray(values, dtype=np.float64).ravel()
    v = v[np.isfinite(v)]
    if v.size == 0:
        return (-1.0, 1.0)
    if symmetric:
        return qgrids.symmetric_range(v, percentile)
    lo = float(np.percentile(v, 100.0 - percentile))
    hi = float(np.percentile(v, percentile))
    if hi <= lo:
        lo, hi = float(v.min()), float(v.max())
    return lo, hi


def clear_surfaces() -> int:
    from .build_structure import clear_collection
    return clear_collection(COLLECTION)
