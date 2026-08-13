"""Rendering and batch processing.

Filenames encode compound, property, state, orbital and the settings that
matter, so a folder of renders is self-describing and two figures made with
different isovalues can never overwrite each other.
"""

from __future__ import annotations

import os
import time
from typing import Any, Dict, List, Optional

import bpy
from bpy.props import BoolProperty, EnumProperty, IntProperty, StringProperty
from bpy.types import Operator

from ..qcr import paths as qpaths
from ..qcr.tools import CancelToken
from . import builder, jobs, scene_builder, scene_setup, state
from .builder import BuildError
from .ops import ADDON_VERSION, _context_data, _record_manifest
from .prefs import get_prefs


# ---------------------------------------------------------------------------
# Filenames
# ---------------------------------------------------------------------------
def settings_tag(props) -> str:
    """A short, stable tag naming the settings that change the picture."""
    p = props
    bits: List[str] = []
    t = p.property_type
    if t in ("ORBITAL", "DENSITY", "SPIN_DENSITY", "EXCITED"):
        bits.append("iso%g" % p.surface.isovalue)
    elif t == "ESP":
        bits.append("d%g" % p.esp.density_isovalue)
        bits.append("esp%g_%g" % (p.esp.vmin, p.esp.vmax))
    elif t == "FUKUI":
        bits.append(p.fukui.mode.lower())
        if p.fukui.mode == "VOLUMETRIC":
            bits.append("iso%g" % p.fukui.isovalue)
    elif t == "NCI":
        bits.append("s%g" % p.nci.rdg_isovalue)
        bits.append("cut%g" % p.nci.density_cutoff)
    elif t == "CHARGES":
        bits.append(p.charges.scheme)
    bits.append(p.render.camera_view.lower())
    return "_".join(b for b in bits if b)


def state_tag(props) -> str:
    t = props.property_type
    if t == "ORBITAL":
        if props.orbital_relative == "ABSOLUTE":
            return "_MO%d" % props.orbital_index
        off = props.orbital_offset
        return "_%s%s" % (props.orbital_relative,
                          ("%+d" % off) if off else "")
    if t == "EXCITED":
        sel = props.excited.state
        if sel not in ("", "NONE"):
            return "_S%s" % sel.partition(":")[2]
    if t == "FUKUI":
        return "_" + props.fukui.kind
    return ""


def build_filename(props, project_name: str) -> str:
    tmpl = props.render.filename_template or \
        "{compound}_{property}{state}_{settings}"
    values = {
        "compound": project_name or "compound",
        "property": props.property_type.lower(),
        "state": state_tag(props),
        "orbital": str(props.orbital_index),
        "settings": settings_tag(props),
        "isovalue": "%g" % props.surface.isovalue,
        "scheme": props.charges.scheme,
        "date": time.strftime("%Y%m%d"),
    }
    try:
        name = tmpl.format(**values)
    except (KeyError, IndexError, ValueError):
        name = "%s_%s%s_%s" % (values["compound"], values["property"],
                               values["state"], values["settings"])
    return qpaths.sanitize_component(name)


def output_directory(context) -> str:
    p = context.scene.qcr
    if p.render.output_dir:
        return qpaths.normalize(bpy.path.abspath(p.render.output_dir))
    prefs = get_prefs(context)
    root = prefs.cache_root() if prefs else os.path.expanduser("~")
    return os.path.join(root, qpaths.sanitize_component(p.project_name
                                                        or "project"), "figures")


EXTENSION = {"PNG": ".png", "TIFF": ".tif", "OPEN_EXR": ".exr"}


# ---------------------------------------------------------------------------
# Render
# ---------------------------------------------------------------------------
def render_still(context, path: str, isolate: bool = True) -> str:
    scene = context.scene
    scene.render.filepath = path
    hidden = scene_setup.isolate_figure(scene) if isolate else []
    try:
        bpy.ops.render.render(write_still=True)
    finally:
        scene_setup.restore_visibility(hidden)
    return path


def write_dpi_sidecar(path: str, props, extra: Optional[Dict[str, Any]] = None
                      ) -> str:
    """Record DPI and physical size next to the image.

    Blender does not write a DPI tag into PNG/TIFF, so the number is stored in
    a sidecar rather than silently lost -- a figure submitted at "300 dpi"
    should be able to prove it.
    """
    r = props.render
    info = {
        "image": os.path.basename(path),
        "pixels": [int(r.resolution_x), int(r.resolution_y)],
        "dpi": int(r.dpi),
        "physical_size_mm": [round(r.resolution_x / r.dpi * 25.4, 2),
                             round(r.resolution_y / r.dpi * 25.4, 2)],
        "physical_size_in": [round(r.resolution_x / r.dpi, 3),
                             round(r.resolution_y / r.dpi, 3)],
        "color_depth": r.color_depth,
        "transparent_background": r.background == "TRANSPARENT",
        "view_transform": r.view_transform,
        "engine": r.engine,
        "samples": int(r.samples),
    }
    if extra:
        info.update(extra)
    import json
    side = os.path.splitext(path)[0] + "_render.json"
    with open(qpaths.extended(side), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(info, fh, indent=2)
    return side


class QCR_OT_render(Operator):
    bl_idname = "qcr.render"
    bl_label = "Render Figure"
    bl_description = ("Render the current figure at full resolution with a "
                      "collision-free, self-describing filename")
    bl_options = {"REGISTER"}

    def execute(self, context):
        p = context.scene.qcr
        outdir = output_directory(context)
        qpaths.ensure_directory(outdir)
        stem = build_filename(p, p.project_name)
        ext = EXTENSION.get(p.render.file_format, ".png")
        path = qpaths.unique_path(outdir, stem, ext, p.render.overwrite)

        scene_setup.setup_render(p.render, context.scene)
        scene_setup.setup_world(p.render, context.scene)
        if context.scene.camera is None:
            scene_setup.frame_camera(p.render, scene=context.scene)
        t0 = time.time()
        try:
            render_still(context, path, isolate=p.render.isolate_figure)
        except RuntimeError as exc:
            self.report({"ERROR"}, "Render failed: %s" % exc)
            return {"CANCELLED"}
        side = write_dpi_sidecar(path, p, {"render_seconds": round(time.time() - t0, 1)})

        try:
            data = _context_data(context)
            m = data["manifest"]
            m.add_figure(path, p.property_type,
                         {"filename_template": p.render.filename_template,
                          "settings_tag": settings_tag(p),
                          "dpi": int(p.render.dpi),
                          "resolution": [p.render.resolution_x,
                                         p.render.resolution_y]})
            m.add_artifact(side, "render_metadata")
            state.save_manifest(data["cache"])
        except BuildError:
            pass
        self.report({"INFO"}, "Rendered %s" % os.path.basename(path))
        state.log("INFO", "Rendered %s (%.1f s)" % (path, time.time() - t0))
        return {"FINISHED"}


class QCR_OT_frame_camera(Operator):
    bl_idname = "qcr.frame_camera"
    bl_label = "Frame Camera"
    bl_description = "Point the camera at the figure and fit it to the frame"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        p = context.scene.qcr
        scene_setup.setup_render(p.render, context.scene)
        reserve = (scene_builder.COLORBAR_RESERVE
                   if scene_builder.wants_colorbar(p) else 0.0)
        info = scene_setup.frame_camera(p.render, scene=context.scene,
                                        reserve_right=reserve)
        scene_setup.setup_lighting(p.render)
        scene_setup.setup_world(p.render, context.scene)
        self.report({"INFO"}, "Camera framed (%s)." % info.get("view"))
        return {"FINISHED"}


class QCR_OT_camera_preset(Operator):
    bl_idname = "qcr.camera_preset"
    bl_label = "Camera Preset"
    bl_options = {"REGISTER", "UNDO"}

    action: EnumProperty(items=[("SAVE", "Save", ""), ("APPLY", "Apply", "")],
                         default="SAVE")

    def execute(self, context):
        scene = context.scene
        if self.action == "SAVE":
            preset = scene_setup.save_camera_preset(scene)
            if not preset:
                self.report({"WARNING"}, "No camera in the scene.")
                return {"CANCELLED"}
            scene["qcr_camera_preset"] = preset
            self.report({"INFO"}, "Camera preset saved with the scene.")
        else:
            preset = scene.get("qcr_camera_preset")
            if not preset:
                self.report({"WARNING"}, "No saved camera preset.")
                return {"CANCELLED"}
            scene_setup.apply_camera_preset(dict(preset), scene)
            self.report({"INFO"}, "Camera preset applied.")
        return {"FINISHED"}


# ---------------------------------------------------------------------------
# Batch
# ---------------------------------------------------------------------------
class QCR_OT_batch_add(Operator):
    bl_idname = "qcr.batch_add"
    bl_label = "Add Folder"
    bl_options = {"REGISTER", "UNDO"}

    directory: StringProperty(subtype="DIR_PATH")
    use_current: BoolProperty(default=False)

    def invoke(self, context, event):
        if self.use_current:
            return self.execute(context)
        context.window_manager.fileselect_add(self)
        return {"RUNNING_MODAL"}

    def execute(self, context):
        p = context.scene.qcr
        path = qpaths.normalize(bpy.path.abspath(
            self.directory or p.project_path))
        if not os.path.isdir(qpaths.extended(path)):
            self.report({"ERROR"}, "Not a folder: %s" % path)
            return {"CANCELLED"}
        for it in p.batch.items:
            if qpaths.key(it.path) == qpaths.key(path):
                self.report({"WARNING"}, "Already in the list.")
                return {"CANCELLED"}
        item = p.batch.items.add()
        item.path = path
        item.name = os.path.basename(path.rstrip("\\/")) or path
        item.enabled = True
        item.status = "queued"
        p.batch.active_index = len(p.batch.items) - 1
        return {"FINISHED"}


class QCR_OT_batch_add_siblings(Operator):
    bl_idname = "qcr.batch_add_siblings"
    bl_label = "Add Sibling Folders"
    bl_description = ("Add every folder beside the current project that also "
                      "looks like a calculation folder")
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        p = context.scene.qcr
        root = qpaths.normalize(bpy.path.abspath(p.project_path))
        parent = os.path.dirname(root.rstrip("\\/"))
        if not os.path.isdir(qpaths.extended(parent)):
            self.report({"ERROR"}, "No parent folder.")
            return {"CANCELLED"}
        existing = {qpaths.key(it.path) for it in p.batch.items}
        added = 0
        for entry in sorted(os.listdir(qpaths.extended(parent))):
            path = os.path.join(parent, entry)
            if not os.path.isdir(qpaths.extended(path)):
                continue
            if qpaths.key(path) in existing:
                continue
            if not _looks_like_project(path):
                continue
            item = p.batch.items.add()
            item.path = path
            item.name = entry
            item.enabled = True
            item.status = "queued"
            added += 1
        self.report({"INFO"} if added else {"WARNING"},
                    "Added %d folder(s)." % added)
        return {"FINISHED"}


def _looks_like_project(path: str, max_depth: int = 2) -> bool:
    for root, dirs, files in os.walk(qpaths.extended(path)):
        for f in files:
            low = f.lower()
            if low.endswith((".gbw", ".out", ".cube", ".wfn", ".wfx")):
                return True
        depth = root[len(path):].count(os.sep)
        if depth >= max_depth:
            dirs[:] = []
    return False


class QCR_OT_batch_remove(Operator):
    bl_idname = "qcr.batch_remove"
    bl_label = "Remove"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        p = context.scene.qcr
        i = p.batch.active_index
        if 0 <= i < len(p.batch.items):
            p.batch.items.remove(i)
            p.batch.active_index = max(0, i - 1)
        return {"FINISHED"}


class QCR_OT_batch_clear(Operator):
    bl_idname = "qcr.batch_clear"
    bl_label = "Clear List"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        context.scene.qcr.batch.items.clear()
        return {"FINISHED"}


class QCR_OT_batch_run(Operator):
    bl_idname = "qcr.batch_run"
    bl_label = "Run Batch"
    bl_description = ("Build and render the same visualisation for every folder "
                      "in the list using identical settings")
    bl_options = {"REGISTER"}

    _timer = None
    _queue: List[int] = []
    _index = 0
    _locked: Dict[str, Any] = {}
    _outdir = ""
    _done = 0
    _failed = 0
    _t0 = 0.0

    def execute(self, context):
        return self.invoke(context, None)

    def invoke(self, context, event):
        p = context.scene.qcr
        self._queue = [i for i, it in enumerate(p.batch.items) if it.enabled]
        if not self._queue:
            self.report({"ERROR"}, "No folders enabled in the batch list.")
            return {"CANCELLED"}
        self._index = 0
        self._done = 0
        self._failed = 0
        self._t0 = time.time()
        self._outdir = output_directory(context)
        qpaths.ensure_directory(self._outdir)
        self._locked = self._capture_locks(p)
        for it in p.batch.items:
            it.status = "queued" if it.enabled else "skipped"

        if jobs.is_background():
            while self._index < len(self._queue):
                self._step(context)
            return self._summary(context)

        wm = context.window_manager
        self._timer = wm.event_timer_add(0.05, window=context.window)
        wm.modal_handler_add(self)
        p.job_running = True
        p.job_label = "Batch"
        return {"RUNNING_MODAL"}

    def _capture_locks(self, p) -> Dict[str, Any]:
        b = p.batch
        locks: Dict[str, Any] = {}
        if b.lock_isovalue:
            locks["isovalue"] = float(p.surface.isovalue)
            locks["fukui_isovalue"] = float(p.fukui.isovalue)
            locks["esp_density_iso"] = float(p.esp.density_isovalue)
            locks["nci_rdg"] = float(p.nci.rdg_isovalue)
        if b.lock_color_range:
            locks["esp_range"] = (float(p.esp.vmin), float(p.esp.vmax))
            locks["charge_range"] = (float(p.charges.vmin), float(p.charges.vmax))
            locks["fukui_range"] = (float(p.fukui.vmin), float(p.fukui.vmax))
            locks["nci_range"] = (float(p.nci.vmin), float(p.nci.vmax))
        if b.lock_orientation:
            locks["orientation"] = list(p.structure.locked_matrix)
            locks["orientation_mode"] = p.structure.orientation
        if b.lock_camera:
            locks["camera"] = scene_setup.save_camera_preset(bpy.context.scene)
        return locks

    def _apply_locks(self, p) -> None:
        L = self._locked
        b = p.batch
        if b.lock_isovalue and "isovalue" in L:
            p.surface.isovalue = L["isovalue"]
            p.fukui.isovalue = L["fukui_isovalue"]
            p.esp.density_isovalue = L["esp_density_iso"]
            p.nci.rdg_isovalue = L["nci_rdg"]
        if b.lock_color_range and "esp_range" in L:
            p.esp.vmin, p.esp.vmax = L["esp_range"]
            p.esp.lock_range = True
            p.esp.auto_range = False
            p.charges.vmin, p.charges.vmax = L["charge_range"]
            p.charges.auto_range = False
            p.fukui.vmin, p.fukui.vmax = L["fukui_range"]
            p.fukui.auto_range = False
            p.nci.vmin, p.nci.vmax = L["nci_range"]
        if b.lock_orientation and "orientation" in L:
            p.structure.locked_matrix = L["orientation"]
            if L.get("orientation_mode") == "LOCKED":
                p.structure.orientation = "LOCKED"

    def modal(self, context, event):
        if event.type == "ESC":
            return self._finish(context, cancelled=True)
        if event.type != "TIMER":
            return {"PASS_THROUGH"}
        if self._index >= len(self._queue):
            return self._finish(context)
        self._step(context)
        context.scene.qcr.job_progress = self._index / max(1, len(self._queue))
        for area in getattr(context.screen, "areas", []):
            area.tag_redraw()
        return {"RUNNING_MODAL"}

    def _step(self, context) -> None:
        p = context.scene.qcr
        idx = self._queue[self._index]
        item = p.batch.items[idx]
        self._index += 1
        item.status = "working"
        original = p.project_path
        try:
            p.project_path = item.path
            root = qpaths.normalize(bpy.path.abspath(item.path))
            project = state.get_project(root)
            if project is None:
                from ..qcr import discovery as _d
                project = _d.scan(root, recursive=p.recursive_scan)
                state.set_project(root, project)
            p.project_name = project.name
            ref = project.reference_job()
            if ref is not None:
                try:
                    p.active_job = ref.stem
                except TypeError:
                    pass
            for role, prop in (("N", "job_n"), ("N+1", "job_np1"),
                               ("N-1", "job_nm1")):
                found = project.by_role(role)
                if found:
                    try:
                        setattr(p.fukui, prop, found[0].stem)
                    except TypeError:
                        pass
            self._apply_locks(p)

            data = _context_data(context)
            prop_type = p.property_type
            if prop_type == "SPECTRUM":
                bpy.ops.qcr.build_spectrum()
                item.status = "done"
                self._done += 1
                return
            prepare = builder.PREPARERS[prop_type]
            build_fn = scene_builder.BUILDERS[prop_type]
            payload = prepare(data, jobs.Progress(), CancelToken())
            meta = build_fn(context, p, payload)
            if p.batch.lock_camera and self._locked.get("camera"):
                scene_setup.apply_camera_preset(self._locked["camera"],
                                                context.scene)
            _record_manifest(context, meta)
            if p.batch.render_after_build:
                stem = build_filename(p, project.name)
                ext = EXTENSION.get(p.render.file_format, ".png")
                path = qpaths.unique_path(self._outdir, stem, ext,
                                          p.render.overwrite)
                scene_setup.setup_render(p.render, context.scene)
                render_still(context, path, isolate=p.render.isolate_figure)
                write_dpi_sidecar(path, p)
                state.log("INFO", "Batch rendered %s" % os.path.basename(path))
            item.status = "done"
            self._done += 1
        except Exception as exc:                       # noqa: BLE001
            item.status = "failed: %s" % str(exc)[:80]
            state.log("ERROR", "Batch item '%s' failed: %s" % (item.name, exc))
            self._failed += 1
        finally:
            if not p.batch.keep_scenes:
                scene_builder.clear_figure()
            p.project_path = original

    def _finish(self, context, cancelled: bool = False):
        wm = context.window_manager
        if self._timer is not None:
            wm.event_timer_remove(self._timer)
            self._timer = None
        p = context.scene.qcr
        p.job_running = False
        p.job_progress = 0.0
        p.job_label = ""
        return self._summary(context, cancelled)

    def _summary(self, context, cancelled: bool = False):
        msg = "Batch %s: %d done, %d failed (%.1f s)" % (
            "cancelled" if cancelled else "complete", self._done, self._failed,
            time.time() - self._t0)
        self.report({"WARNING"} if self._failed else {"INFO"}, msg)
        state.log("INFO", msg)
        return {"CANCELLED"} if cancelled else {"FINISHED"}


CLASSES = (QCR_OT_render, QCR_OT_frame_camera, QCR_OT_camera_preset,
           QCR_OT_batch_add, QCR_OT_batch_add_siblings, QCR_OT_batch_remove,
           QCR_OT_batch_clear, QCR_OT_batch_run)
