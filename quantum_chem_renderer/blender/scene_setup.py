"""Camera, lighting, world and render configuration for publication figures.

Defaults are chosen for scientific accuracy rather than for looking cinematic:
orthographic camera (no perspective distortion of bond lengths), neutral
lighting with no colour cast, and the **Standard** view transform so that a
colour map renders as the exact RGB it was computed as.  Filmic/AgX tone
mapping silently changes mapped colours and therefore the reader's
interpretation of an ESP or NCI figure; it is available but not the default.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import bpy
import numpy as np
from mathutils import Euler, Matrix, Vector

from . import materials
from .build_structure import get_collection, link

CAMERA_NAME = "QCR_Camera"
LIGHT_COLLECTION = "QCR Lighting"
WORLD_NAME = "QCR_World"

VIEW_DIRECTIONS = {
    # (direction the camera looks along, up vector)
    "FRONT": ((0.0, -1.0, 0.0), (0.0, 0.0, 1.0)),
    "TOP": ((0.0, 0.0, -1.0), (0.0, 1.0, 0.0)),
    "RIGHT": ((1.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
    "ISO": ((0.7, -0.7, -0.45), (0.0, 0.0, 1.0)),
}


# ---------------------------------------------------------------------------
# Camera
# ---------------------------------------------------------------------------
def scene_bounds(objects: Optional[Sequence[bpy.types.Object]] = None
                 ) -> Tuple[np.ndarray, np.ndarray]:
    """World-space bounding box of the relevant objects."""
    objs = objects
    if objs is None:
        objs = [o for o in bpy.context.scene.objects
                if o.type in {"MESH", "CURVE", "FONT"}
                and o.name.startswith("QCR_")
                and not o.name.startswith("QCR_legend")]
    pts: List[np.ndarray] = []
    for o in objs:
        mw = np.array(o.matrix_world)
        for c in o.bound_box:
            v = np.array([c[0], c[1], c[2], 1.0])
            pts.append((mw @ v)[:3])
    if not pts:
        return np.array([-5.0, -5.0, -5.0]), np.array([5.0, 5.0, 5.0])
    p = np.array(pts)
    return p.min(axis=0), p.max(axis=0)


def get_camera(create: bool = True) -> Optional[bpy.types.Object]:
    cam = bpy.data.objects.get(CAMERA_NAME)
    if cam is None and create:
        data = bpy.data.cameras.new(CAMERA_NAME)
        cam = bpy.data.objects.new(CAMERA_NAME, data)
        link(cam, get_collection(LIGHT_COLLECTION))
    return cam


def frame_camera(settings, objects: Optional[Sequence[bpy.types.Object]] = None,
                 scene: Optional[bpy.types.Scene] = None,
                 reserve_right: float = 0.0) -> Dict[str, object]:
    """Place and size the camera so the scene exactly fills the frame.

    ``reserve_right`` keeps a fraction of the frame width free on the right for
    a colour bar, by widening the view and shifting the principal point.  The
    molecule is then centred in the remaining area rather than overlapping the
    legend.
    """
    scene = scene or bpy.context.scene
    cam = get_camera()
    scene.camera = cam
    data = cam.data

    lo, hi = scene_bounds(objects)
    center = 0.5 * (lo + hi)
    extent = hi - lo
    radius = float(np.linalg.norm(extent)) * 0.5
    if radius <= 0:
        radius = 5.0
    margin = float(settings.camera_margin)

    if settings.camera_view == "CURRENT":
        direction, up = _viewport_direction()
    else:
        direction, up = VIEW_DIRECTIONS.get(settings.camera_view,
                                            VIEW_DIRECTIONS["FRONT"])
    d = np.array(direction, dtype=np.float64)
    d /= np.linalg.norm(d)
    up_v = np.array(up, dtype=np.float64)

    distance = max(radius * 4.0, 10.0)
    cam.location = tuple(center - d * distance)
    cam.rotation_euler = _look_at(d, up_v)

    aspect = (scene.render.resolution_x /
              max(1.0, float(scene.render.resolution_y)))
    # Fit the *projected* extent, not the bounding-box diagonal: a flat
    # complex viewed face-on should fill the frame rather than sit in the
    # middle of a frame sized for its diagonal.
    span_x, span_y = _projected_extent(lo, hi, d, up_v)
    # Blender's ortho_scale (and the sensor fit) spans the larger render
    # dimension, so the required scale differs between landscape and portrait.
    if aspect >= 1.0:
        needed = max(span_x, span_y * aspect)
    else:
        needed = max(span_x / max(aspect, 1e-6), span_y)
    needed = max(needed, 1e-3) * margin

    reserve = max(0.0, min(0.4, float(reserve_right)))
    if reserve > 0.0:
        needed /= (1.0 - reserve)

    if settings.camera_type == "ORTHO":
        data.type = "ORTHO"
        data.ortho_scale = needed
    else:
        data.type = "PERSP"
        data.lens = 85.0
        half_fov = float(data.angle) * 0.5
        distance = needed * 0.5 / max(1e-6, math.tan(half_fov)) + radius
        cam.location = tuple(center - d * distance)
    # Clip planes hug the scene.  A near plane of 0.01 with a far plane of a
    # few hundred gives a depth-buffer ratio in the thousands, and EEVEE then
    # eats chunks out of the geometry nearest the camera (atoms appear sliced
    # open).  A tight range keeps depth precision uniform across the molecule.
    span = max(radius * 1.8, 1.0)
    data.clip_start = max(distance - span, distance * 1e-3, 1e-3)
    data.clip_end = distance + span
    # A positive shift_x moves the frame right, so the subject renders to the
    # left and the reserved strip on the right stays empty.
    data.shift_x = reserve * 0.5
    data.shift_y = 0.0

    return {"view": settings.camera_view, "type": settings.camera_type,
            "center": [float(x) for x in center],
            "ortho_scale": float(getattr(data, "ortho_scale", 0.0)),
            "location": [float(x) for x in cam.location],
            "rotation_euler": [float(x) for x in cam.rotation_euler],
            "margin": margin, "reserve_right": reserve,
            "shift_x": float(data.shift_x)}


def _projected_extent(lo: np.ndarray, hi: np.ndarray, direction: np.ndarray,
                      up: np.ndarray) -> Tuple[float, float]:
    """Width/height of the bounding box projected onto the camera plane."""
    z = direction / np.linalg.norm(direction)
    if abs(float(z @ up)) > 0.99:
        up = np.array([0.0, 1.0, 0.0])
    x = np.cross(z, up)
    x /= np.linalg.norm(x)
    y = np.cross(x, z)
    corners = np.array([[a, b, c] for a in (lo[0], hi[0])
                        for b in (lo[1], hi[1]) for c in (lo[2], hi[2])])
    px = corners @ x
    py = corners @ y
    return float(px.max() - px.min()), float(py.max() - py.min())


def _look_at(direction: np.ndarray, up: np.ndarray) -> Euler:
    d = Vector(tuple(direction))
    d.normalize()
    quat = (-d).to_track_quat("Z", "Y")
    return quat.to_euler()


def _viewport_direction() -> Tuple[Tuple[float, float, float],
                                   Tuple[float, float, float]]:
    for area in getattr(bpy.context, "screen", None).areas if \
            getattr(bpy.context, "screen", None) else []:
        if area.type == "VIEW_3D":
            for space in area.spaces:
                if space.type == "VIEW_3D" and space.region_3d:
                    m = space.region_3d.view_matrix.inverted()
                    fwd = -np.array(m.col[2][:3])
                    up = np.array(m.col[1][:3])
                    return tuple(fwd), tuple(up)
    return VIEW_DIRECTIONS["FRONT"]


def save_camera_preset(scene: bpy.types.Scene) -> Dict[str, object]:
    cam = scene.camera
    if cam is None:
        return {}
    return {"location": [float(x) for x in cam.location],
            "rotation_euler": [float(x) for x in cam.rotation_euler],
            "type": cam.data.type,
            "ortho_scale": float(getattr(cam.data, "ortho_scale", 0.0)),
            "lens": float(getattr(cam.data, "lens", 50.0))}


def apply_camera_preset(preset: Dict[str, object],
                        scene: Optional[bpy.types.Scene] = None) -> bool:
    scene = scene or bpy.context.scene
    if not preset:
        return False
    cam = get_camera()
    scene.camera = cam
    cam.location = tuple(preset.get("location", (0, -10, 0)))
    cam.rotation_euler = tuple(preset.get("rotation_euler", (1.5708, 0, 0)))
    cam.data.type = preset.get("type", "ORTHO")
    if "ortho_scale" in preset:
        cam.data.ortho_scale = float(preset["ortho_scale"])
    if "lens" in preset:
        cam.data.lens = float(preset["lens"])
    return True


# ---------------------------------------------------------------------------
# Lighting
# ---------------------------------------------------------------------------
def clear_lights() -> None:
    coll = bpy.data.collections.get(LIGHT_COLLECTION)
    if coll is None:
        return
    for obj in list(coll.objects):
        if obj.type == "LIGHT":
            data = obj.data
            bpy.data.objects.remove(obj, do_unlink=True)
            if data.users == 0:
                bpy.data.lights.remove(data)


def _camera_frame(scene: bpy.types.Scene) -> Tuple[np.ndarray, np.ndarray,
                                                   np.ndarray]:
    """(right, up, toward_viewer) unit vectors of the active camera."""
    cam = scene.camera
    if cam is None:
        return (np.array([1.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0]),
                np.array([0.0, 1.0, 0.0]))
    q = cam.matrix_world.to_quaternion()
    right = np.array(q @ Vector((1.0, 0.0, 0.0)))
    up = np.array(q @ Vector((0.0, 1.0, 0.0)))
    toward = np.array(q @ Vector((0.0, 0.0, 1.0)))
    return right, up, toward


def _direction(right, up, toward, azimuth_deg: float, elevation_deg: float
               ) -> np.ndarray:
    """Unit vector from the subject toward a light, in camera-relative angles.

    ``azimuth`` is measured to the right of the viewing axis and ``elevation``
    above it, so a light stays in the same place relative to the viewer when
    the camera moves -- which is what keeps a figure series consistent.
    """
    az = math.radians(azimuth_deg)
    el = math.radians(elevation_deg)
    d = (right * math.sin(az) * math.cos(el)
         + up * math.sin(el)
         + toward * math.cos(az) * math.cos(el))
    n = np.linalg.norm(d)
    return d / n if n > 1e-9 else toward


def setup_lighting(settings, objects: Optional[Sequence[bpy.types.Object]] = None,
                   scene: Optional[bpy.types.Scene] = None
                   ) -> Dict[str, object]:
    """Neutral three-point studio lighting, positioned relative to the camera.

    Camera-relative matters: with fixed world directions the key light ended up
    *behind* the subject for the default front view, which lights the far side
    and leaves the faces you actually see flat.
    """
    clear_lights()
    scene = scene or bpy.context.scene
    coll = get_collection(LIGHT_COLLECTION)
    lo, hi = scene_bounds(objects)
    center = 0.5 * (lo + hi)
    radius = max(float(np.linalg.norm(hi - lo)) * 0.5, 1.0)
    e = float(settings.light_energy)
    right, up, toward = _camera_frame(scene)
    key_az = float(getattr(settings, "key_azimuth", -30.0))
    key_el = float(getattr(settings, "key_elevation", 35.0))

    # Contrast dims the secondary lights relative to the key.  Flat lighting on
    # a white background leaves a white hydrogen with no visible edge; deeper
    # shading is what gives it form.
    c = float(getattr(settings, "light_contrast", 0.0))
    fill_f = 1.0 - 0.70 * c
    back_f = 1.0 - 0.50 * c

    # Angles are (azimuth, elevation) relative to the camera.  The key sits on
    # the viewer's side so the visible faces are the lit ones.
    if settings.lighting == "FLAT":
        specs = [("key", (0.0, 10.0), 2.6 * e, 1.6)]
    elif settings.lighting == "RIM":
        specs = [("key", (key_az, key_el), 3.0 * e, 1.0),
                 ("fill", (-key_az * 1.4, -10.0), 1.2 * e * fill_f, 1.8),
                 ("rim", (180.0 + key_az, 25.0), 2.4 * e * back_f, 0.8)]
    else:
        specs = [("key", (key_az, key_el), 3.0 * e, 1.0),
                 ("fill", (-key_az * 1.4, -5.0), 1.1 * e * fill_f, 1.9),
                 ("back", (180.0 - key_az, 30.0), 1.2 * e * back_f, 1.3)]

    created = []
    for name, angles, energy, size in specs:
        d = _direction(right, up, toward, angles[0], angles[1])
        light = bpy.data.lights.new("QCR_light_%s" % name, type="AREA")
        light.energy = energy * (radius ** 2) * 12.0
        light.color = (1.0, 1.0, 1.0)
        light.size = radius * size
        if hasattr(light, "use_shadow"):
            light.use_shadow = bool(settings.use_shadows)
        obj = bpy.data.objects.new("QCR_light_%s" % name, light)
        obj.location = tuple(center + d * radius * 4.0)
        obj.rotation_euler = _look_at(-d, np.array([0.0, 0.0, 1.0]))
        link(obj, coll)
        created.append(obj.name)
    return {"preset": settings.lighting, "lights": created,
            "energy_scale": e, "contrast": c,
            "key_azimuth": key_az, "key_elevation": key_el,
            "camera_relative": True,
            "shadows": bool(settings.use_shadows)}


# ---------------------------------------------------------------------------
# World and render
# ---------------------------------------------------------------------------
def setup_world(settings, scene: Optional[bpy.types.Scene] = None
                ) -> Dict[str, object]:
    scene = scene or bpy.context.scene
    world = bpy.data.worlds.get(WORLD_NAME)
    if world is None:
        world = bpy.data.worlds.new(WORLD_NAME)
    scene.world = world
    world.use_nodes = True
    nt = world.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputWorld")
    bg = nt.nodes.new("ShaderNodeBackground")
    bg.location = (-200, 0)

    if settings.background == "WHITE":
        color, strength = (1.0, 1.0, 1.0, 1.0), 1.0
    elif settings.background == "DARK":
        color, strength = (0.045, 0.045, 0.05, 1.0), 1.0
    elif settings.background == "CUSTOM":
        c = settings.background_color
        color, strength = (c[0], c[1], c[2], 1.0), 1.0
    else:  # transparent -- still light the scene neutrally
        color, strength = (0.5, 0.5, 0.5, 1.0), 0.35

    bg.inputs["Color"].default_value = color
    bg.inputs["Strength"].default_value = strength
    nt.links.new(bg.outputs["Background"], out.inputs["Surface"])

    scene.render.film_transparent = (settings.background == "TRANSPARENT")
    return {"background": settings.background,
            "transparent": scene.render.film_transparent,
            "color": list(color[:3]), "strength": strength}


def setup_render(settings, scene: Optional[bpy.types.Scene] = None
                 ) -> Dict[str, object]:
    scene = scene or bpy.context.scene
    r = scene.render
    engine = "CYCLES" if settings.engine == "CYCLES" else "BLENDER_EEVEE"
    engine = _resolve_engine(engine)
    try:
        r.engine = engine
    except TypeError:
        r.engine = _resolve_engine("BLENDER_EEVEE")

    r.resolution_x = int(settings.resolution_x)
    r.resolution_y = int(settings.resolution_y)
    r.resolution_percentage = 100

    fmt = r.image_settings
    fmt.file_format = settings.file_format
    if settings.file_format in {"PNG", "TIFF"}:
        try:
            fmt.color_depth = settings.color_depth
        except TypeError:
            pass
        fmt.color_mode = "RGBA" if r.film_transparent else "RGB"
        if settings.file_format == "PNG":
            fmt.compression = 15
    elif settings.file_format == "OPEN_EXR":
        fmt.color_mode = "RGBA"

    # Colour management: Standard keeps mapped colours numerically faithful.
    try:
        scene.view_settings.view_transform = {
            "STANDARD": "Standard", "AGX": "AgX", "FILMIC": "Filmic"
        }.get(settings.view_transform, "Standard")
    except TypeError:
        pass
    try:
        scene.view_settings.look = "None"
        scene.view_settings.exposure = 0.0
        scene.view_settings.gamma = 1.0
    except (TypeError, AttributeError):
        pass

    if engine == "CYCLES":
        cy = getattr(scene, "cycles", None)
        if cy is not None:
            cy.samples = int(settings.samples)
            cy.preview_samples = max(8, int(settings.samples) // 4)
            if hasattr(cy, "use_denoising"):
                cy.use_denoising = True
            if hasattr(cy, "use_fast_gi"):
                cy.use_fast_gi = False
    else:
        ee = getattr(scene, "eevee", None)
        if ee is not None:
            for attr in ("taa_render_samples", "taa_samples"):
                if hasattr(ee, attr):
                    setattr(ee, attr, int(settings.samples))
            for attr, value in (("use_raytracing", True),
                                ("use_shadows", bool(settings.use_shadows))):
                if hasattr(ee, attr):
                    try:
                        setattr(ee, attr, value)
                    except (TypeError, AttributeError):
                        pass
            _setup_eevee_ao(ee, settings)

    _setup_freestyle(settings, scene)
    return {"engine": engine, "samples": int(settings.samples),
            "resolution": [r.resolution_x, r.resolution_y],
            "dpi": int(settings.dpi),
            "physical_size_mm": [round(r.resolution_x / settings.dpi * 25.4, 2),
                                 round(r.resolution_y / settings.dpi * 25.4, 2)],
            "file_format": settings.file_format,
            "color_depth": settings.color_depth,
            "view_transform": settings.view_transform,
            "transparent_background": bool(r.film_transparent)}


def _setup_eevee_ao(ee, settings) -> None:
    """Enable ambient occlusion in whichever EEVEE this build ships.

    Blender 4.1 and earlier had ``use_gtao`` / ``gtao_distance``.  EEVEE Next
    (4.2+, and 5.0) removed both and folds ambient occlusion into **Fast GI**,
    which additionally requires ray tracing to be on.  Setting only the old
    names -- as this add-on originally did -- silently does nothing on 5.0, so
    the AO control appeared to have no effect at all.
    """
    enabled = bool(settings.use_ao)
    distance = float(settings.ao_distance)

    if hasattr(ee, "use_gtao"):                      # EEVEE Legacy
        try:
            ee.use_gtao = enabled
            if hasattr(ee, "gtao_distance"):
                ee.gtao_distance = distance
        except (TypeError, AttributeError):
            pass
        return

    if not hasattr(ee, "use_fast_gi"):               # unknown build; skip
        return
    try:
        ee.use_fast_gi = enabled
        if not enabled:
            return
        ee.use_raytracing = True
        if hasattr(ee, "fast_gi_method"):
            # Occlusion only: global illumination would tint the atoms with
            # bounced colour, which is not wanted in a scientific figure.
            ee.fast_gi_method = "AMBIENT_OCCLUSION_ONLY"
        if hasattr(ee, "fast_gi_distance"):
            ee.fast_gi_distance = distance
        # The defaults (2 rays, 8 steps, half resolution) are built for
        # real-time viewport work and leave visible noise in a still.
        for attr, value in (("fast_gi_ray_count", 8),
                            ("fast_gi_step_count", 16),
                            ("fast_gi_resolution", "1"),
                            ("fast_gi_quality", 0.5)):
            if hasattr(ee, attr):
                try:
                    setattr(ee, attr, value)
                except (TypeError, ValueError):
                    pass
    except (TypeError, AttributeError):
        pass


def _resolve_engine(preferred: str) -> str:
    """Return an engine identifier this Blender build actually offers."""
    try:
        items = [i.identifier for i in
                 bpy.types.RenderSettings.bl_rna.properties["engine"].enum_items]
    except (KeyError, AttributeError):
        return preferred
    if preferred in items:
        return preferred
    if preferred == "CYCLES":
        # Cycles ships disabled in some builds; enable it on demand.
        try:
            import addon_utils
            addon_utils.enable("cycles", default_set=False, persistent=True)
            items = [i.identifier for i in
                     bpy.types.RenderSettings.bl_rna.properties["engine"].enum_items]
            if "CYCLES" in items:
                return "CYCLES"
        except Exception:
            pass
    for candidate in ("BLENDER_EEVEE", "BLENDER_EEVEE_NEXT"):
        if candidate in items:
            return candidate
    return items[0] if items else preferred


def _setup_freestyle(settings, scene: bpy.types.Scene) -> None:
    try:
        scene.render.use_freestyle = bool(settings.outline)
    except AttributeError:
        return
    if not settings.outline:
        return
    vl = scene.view_layers[0]
    try:
        vl.use_freestyle = True
        fs = vl.freestyle_settings
        if not fs.linesets:
            fs.linesets.new("QCR_outline")
        ls = fs.linesets[0]
        ls.select_silhouette = True
        ls.select_border = True
        ls.select_crease = False
        ls.linestyle.thickness = float(settings.outline_thickness)
        ls.linestyle.color = (0.0, 0.0, 0.0)
    except (AttributeError, RuntimeError):
        pass


def apply_all(settings, objects: Optional[Sequence[bpy.types.Object]] = None,
              scene: Optional[bpy.types.Scene] = None,
              camera_preset: Optional[Dict[str, object]] = None,
              reserve_right: float = 0.0) -> Dict[str, object]:
    """One call to configure world, render, lighting and camera."""
    scene = scene or bpy.context.scene
    world = setup_world(settings, scene)
    render = setup_render(settings, scene)
    # The camera is framed first: the lights are placed relative to it.
    if camera_preset:
        apply_camera_preset(camera_preset, scene)
        camera = dict(camera_preset)
        camera["source"] = "preset"
    else:
        camera = frame_camera(settings, objects, scene,
                              reserve_right=reserve_right)
    lights = setup_lighting(settings, objects, scene)
    return {"world": world, "render": render, "lighting": lights,
            "camera": camera}


#: Prefix of every object this add-on creates.
FIGURE_PREFIX = "QCR_"


def isolate_figure(scene: Optional[bpy.types.Scene] = None
                   ) -> List[Tuple[bpy.types.Object, bool]]:
    """Hide everything the add-on did not create, and report what was hidden.

    A fresh Blender file contains a cube, a camera and a light; without this,
    every figure rendered from the default startup scene has a grey box in the
    middle of the molecule.  The user's objects are only hidden from
    *rendering*, and :func:`restore_visibility` puts them back.
    """
    scene = scene or bpy.context.scene
    changed: List[Tuple[bpy.types.Object, bool]] = []
    for obj in scene.objects:
        if obj.name.startswith(FIGURE_PREFIX):
            continue
        if obj.type not in {"MESH", "CURVE", "FONT", "SURFACE", "META",
                            "VOLUME", "GPENCIL", "GREASEPENCIL"}:
            continue
        if not obj.hide_render:
            changed.append((obj, obj.hide_render))
            obj.hide_render = True
    return changed


def restore_visibility(changed: Sequence[Tuple[bpy.types.Object, bool]]) -> None:
    for obj, previous in changed:
        try:
            obj.hide_render = previous
        except ReferenceError:
            pass
