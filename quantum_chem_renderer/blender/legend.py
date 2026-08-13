"""Colour bars, legends and panel labels rendered as scene geometry.

Drawing the legend as real geometry (rather than as a viewport overlay) means
it appears in the render at the requested resolution, is positioned exactly,
and survives batch rendering.  Legend objects are parented to the camera so
they stay put whatever the molecule does.

Every colour bar states its units and, for diverging maps, what the two ends
physically mean -- a bar without that is decoration, not information.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import bpy
import numpy as np
from mathutils import Matrix

from ..qcr import colormaps
from . import materials
from .build_structure import clear_collection, get_collection, link

COLLECTION = "QCR Legend"


def _camera_plane_object(name: str, verts: np.ndarray, faces: np.ndarray,
                         coll: bpy.types.Collection) -> bpy.types.Object:
    me = bpy.data.meshes.new(name)
    me.from_pydata([tuple(v) for v in verts], [], [tuple(f) for f in faces])
    me.update()
    obj = bpy.data.objects.new(name, me)
    link(obj, coll)
    return obj


def frame_metrics(scene: bpy.types.Scene) -> Optional[Tuple[float, float, float]]:
    """(frame_width, frame_height, depth) in camera-local units.

    ``depth`` is chosen just inside the near clip plane so legend geometry is
    always in front of the molecule and never clipped away.
    """
    cam = scene.camera
    if cam is None:
        return None
    data = cam.data
    aspect = scene.render.resolution_x / max(1.0, float(scene.render.resolution_y))
    near, far = float(data.clip_start), float(data.clip_end)
    # Just inside the near plane: in front of every molecule object, but far
    # enough from the plane that no rounding pushes it outside the frustum.
    depth = near + 0.02 * max(far - near, 1e-6)
    if data.type == "ORTHO":
        scale = float(data.ortho_scale)
    else:
        import math
        scale = 2.0 * depth * math.tan(float(data.angle) * 0.5)
    if aspect >= 1.0:
        return scale, scale / aspect, depth
    return scale * aspect, scale, depth


def _attach_to_camera(obj: bpy.types.Object, scene: bpy.types.Scene,
                      x: float, y: float, depth: Optional[float] = None) -> None:
    """Place an object in the camera's view plane at normalised (x, y).

    ``x``/``y`` run from -0.5 to 0.5 across the frame.

    The parent inverse is explicitly reset to identity.  Blender's default is
    the parent's inverted world matrix, which cancels the parent transform and
    would leave the object sitting at those coordinates in *world* space --
    i.e. a grey rectangle floating in the middle of the molecule.
    """
    cam = scene.camera
    if cam is None:
        return
    metrics = frame_metrics(scene)
    if metrics is None:
        return
    w, h, auto_depth = metrics
    d = auto_depth if depth is None else abs(depth)
    obj.parent = cam
    obj.matrix_parent_inverse = Matrix.Identity(4)
    obj.location = (x * w, y * h, -d)
    obj.rotation_euler = (0.0, 0.0, 0.0)


def color_bar(cmap_name: str, vmin: float, vmax: float, label: str = "",
              unit: str = "", negative_text: str = "", positive_text: str = "",
              n_steps: int = 64, scene: Optional[bpy.types.Scene] = None,
              x: float = 0.355, y: float = 0.0,
              width: float = 0.032, height: float = 0.45,
              text_color=(0.05, 0.05, 0.05),
              coll: Optional[bpy.types.Collection] = None
              ) -> Dict[str, object]:
    """Vertical colour bar with numeric end labels and sign meanings."""
    scene = scene or bpy.context.scene
    coll = coll or get_collection(COLLECTION)
    cmap = colormaps.get(cmap_name)

    metrics = frame_metrics(scene)
    if metrics is None:
        return {"error": "no camera"}
    frame_w, frame_h, _depth = metrics

    bar_w = width * frame_w
    bar_h = height * frame_h
    verts: List[Tuple[float, float, float]] = []
    faces: List[Tuple[int, int, int, int]] = []
    cols: List[Tuple[float, float, float]] = []
    for i in range(n_steps):
        t0 = i / n_steps
        t1 = (i + 1) / n_steps
        y0 = (t0 - 0.5) * bar_h
        y1 = (t1 - 0.5) * bar_h
        base = len(verts)
        verts += [(-bar_w / 2, y0, 0.0), (bar_w / 2, y0, 0.0),
                  (bar_w / 2, y1, 0.0), (-bar_w / 2, y1, 0.0)]
        faces.append((base, base + 1, base + 2, base + 3))
        c = cmap(0.5 * (t0 + t1))
        cols += [tuple(c)] * 4

    obj = _camera_plane_object("QCR_legend_colorbar", np.array(verts),
                               np.array(faces, dtype=object), coll)
    materials.set_vertex_colors(obj.data, np.array(cols))
    obj.data.materials.append(
        materials.vertex_color_material("legend_bar", "MATTE"))
    _attach_to_camera(obj, scene, x, y)

    text_size = 0.028 * frame_h
    # Space between the right edge of the bar and the right edge of the frame.
    label_room = max(0.05, 0.5 - (x + width * 1.2)) * frame_w
    entries: List[Tuple[str, float]] = [
        ("%.3g" % vmax, y + height * 0.5 + 0.03),
        ("%.3g" % vmin, y - height * 0.5 - 0.03),
    ]
    for text, ty in entries:
        _text_object(text, scene, coll, x + width * 1.2, ty, text_size,
                     text_color, align="LEFT")
    if label:
        _text_object(label, scene, coll, x, y + height * 0.5 + 0.075,
                     fit_size(label, (0.5 - x) * 2.0 * frame_w,
                              text_size * 1.05),
                     text_color, align="CENTER")
    if unit:
        _text_object(unit, scene, coll, x + width * 1.2,
                     y - height * 0.5 - 0.075, text_size * 0.92, text_color,
                     align="LEFT")
    if positive_text:
        _text_object(positive_text, scene, coll, x + width * 1.2,
                     y + height * 0.34,
                     fit_size(positive_text, label_room, text_size * 0.85),
                     text_color, align="LEFT")
    if negative_text:
        _text_object(negative_text, scene, coll, x + width * 1.2,
                     y - height * 0.34,
                     fit_size(negative_text, label_room, text_size * 0.85),
                     text_color, align="LEFT")

    return {"colormap": cmap_name, "vmin": float(vmin), "vmax": float(vmax),
            "label": label, "unit": unit,
            "negative_meaning": negative_text, "positive_meaning": positive_text,
            "object": obj.name}


#: Mean glyph advance as a fraction of the font size, for the default font.
#: Only used to *shrink* text that would otherwise run off the frame, so a
#: rough estimate is enough and erring small is safe.
_GLYPH_ADVANCE = 0.52


def fit_size(text: str, max_width: float, desired: float,
             minimum_factor: float = 0.55) -> float:
    """Largest font size at or below ``desired`` that keeps ``text`` inside
    ``max_width``.  Never shrinks below ``minimum_factor`` x desired, because
    unreadably small is worse than slightly clipped."""
    n = max(1, len(str(text)))
    fitted = max_width / (_GLYPH_ADVANCE * n)
    return max(min(desired, fitted), desired * minimum_factor)


def _text_object(text: str, scene: bpy.types.Scene, coll: bpy.types.Collection,
                 x: float, y: float, size: float, color, align: str = "CENTER"
                 ) -> bpy.types.Object:
    cu = bpy.data.curves.new("QCR_legend_text", type="FONT")
    cu.body = str(text)
    cu.size = size
    cu.align_x = align
    cu.align_y = "CENTER"
    obj = bpy.data.objects.new("QCR_legend_text", cu)
    cu.materials.append(materials.emission_material(
        "legend_text_%02x%02x%02x" % tuple(int(255 * c) for c in color[:3]),
        color))
    link(obj, coll)
    _attach_to_camera(obj, scene, x, y)
    return obj


def phase_legend(entries: Sequence[Dict[str, object]],
                 scene: Optional[bpy.types.Scene] = None,
                 x: float = -0.42, y: float = 0.40,
                 text_color=(0.05, 0.05, 0.05),
                 coll: Optional[bpy.types.Collection] = None) -> Dict[str, object]:
    """Swatch + caption list, used for orbital phases and QTAIM point types."""
    scene = scene or bpy.context.scene
    coll = coll or get_collection(COLLECTION)
    metrics = frame_metrics(scene)
    if metrics is None:
        return {"error": "no camera"}
    frame_w, frame_h, _depth = metrics
    size = 0.026 * frame_h
    step = 0.045

    for k, e in enumerate(entries):
        yy = y - k * step
        color = e.get("color", (0.5, 0.5, 0.5))
        half_w, half_h = 0.016 * frame_w, 0.011 * frame_h
        verts = np.array([(-half_w, -half_h, 0), (half_w, -half_h, 0),
                          (half_w, half_h, 0), (-half_w, half_h, 0)])
        obj = _camera_plane_object("QCR_legend_swatch", verts,
                                   np.array([(0, 1, 2, 3)], dtype=object), coll)
        obj.data.materials.append(materials.emission_material(
            "legend_sw_%d" % k, color))
        _attach_to_camera(obj, scene, x, yy)
        _text_object(str(e.get("label", "")), scene, coll, x + 0.026, yy,
                     size, text_color, align="LEFT")
    return {"entries": [dict(e) for e in entries]}


def panel_label(text: str, scene: Optional[bpy.types.Scene] = None,
                x: float = -0.45, y: float = 0.45, size: float = 0.055,
                color=(0.03, 0.03, 0.03),
                coll: Optional[bpy.types.Collection] = None) -> Optional[str]:
    """The 'a'/'b'/'c' label for a multi-panel figure."""
    if not text:
        return None
    scene = scene or bpy.context.scene
    coll = coll or get_collection(COLLECTION)
    metrics = frame_metrics(scene)
    if metrics is None:
        return None
    _w, frame_h, _d = metrics
    obj = _text_object(text, scene, coll, x, y, size * frame_h, color,
                       align="LEFT")
    obj.name = "QCR_legend_panel"
    return obj.name


def title(text: str, scene: Optional[bpy.types.Scene] = None,
          x: float = -0.42, y: float = 0.43, size: float = 0.055,
          color=(0.03, 0.03, 0.03),
          coll: Optional[bpy.types.Collection] = None) -> Optional[str]:
    """Large heading in the top-left corner, e.g. ``HOMO``.

    Separate from :func:`panel_label`, so a multi-panel figure can carry both
    ``(a)`` and ``HOMO`` the way journal figures usually do.
    """
    if not text:
        return None
    scene = scene or bpy.context.scene
    coll = coll or get_collection(COLLECTION)
    metrics = frame_metrics(scene)
    if metrics is None:
        return None
    frame_w, frame_h, _d = metrics
    fitted = fit_size(text, frame_w * 0.45, size * frame_h, minimum_factor=0.5)
    obj = _text_object(text, scene, coll, x, y, fitted, color, align="LEFT")
    obj.name = "QCR_legend_title"
    return obj.name


def caption(text: str, scene: Optional[bpy.types.Scene] = None,
            x: float = 0.0, y: float = -0.45, size: float = 0.026,
            color=(0.15, 0.15, 0.15),
            coll: Optional[bpy.types.Collection] = None) -> Optional[str]:
    """A one-line method caption under the figure (level of theory, isovalue).

    Putting the isovalue in the image itself is the single cheapest way to
    make a figure reproducible.
    """
    if not text:
        return None
    scene = scene or bpy.context.scene
    coll = coll or get_collection(COLLECTION)
    metrics = frame_metrics(scene)
    if metrics is None:
        return None
    frame_w, frame_h, _d = metrics
    fitted = fit_size(text, frame_w * 0.94, size * frame_h,
                      minimum_factor=0.45)
    obj = _text_object(text, scene, coll, x, y, fitted, color, align="CENTER")
    obj.name = "QCR_legend_caption"
    return obj.name


def clear() -> int:
    return clear_collection(COLLECTION)


def text_color_for_background(background: str) -> Tuple[float, float, float]:
    return (0.93, 0.93, 0.93) if background == "DARK" else (0.05, 0.05, 0.05)
