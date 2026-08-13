"""Operators: project scanning, building, generation, export, rendering."""

from __future__ import annotations

import json
import os
import time
from typing import Any, Dict, List, Optional, Sequence

import bpy
import numpy as np
from bpy.props import BoolProperty, EnumProperty, IntProperty, StringProperty
from bpy.types import Operator

from ..qcr import colormaps, discovery, elements
from ..qcr import fukui as qfukui
from ..qcr import multiwfn_out as mw
from ..qcr import nci as qnci
from ..qcr import paths as qpaths
from ..qcr import spectra as qspectra
from ..qcr import svgplot, tools as qtools
from . import (build_qtaim, build_structure, builder, jobs, legend, props as
               qprops, scene_builder, scene_setup, state)
from .builder import BuildError
from .prefs import get_prefs

ADDON_VERSION = "1.3.0"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _context_data(context) -> Dict[str, Any]:
    """Snapshot everything the worker thread needs.

    The worker must not read Blender properties, so every value it uses is
    copied here on the main thread.
    """
    p = context.scene.qcr
    prefs = get_prefs(context)
    if prefs is None:
        raise BuildError("Add-on preferences are unavailable.")
    root = qpaths.normalize(bpy.path.abspath(p.project_path))
    project = state.get_project(root)
    if project is None:
        raise BuildError("Scan a project folder first.")
    cache = state.get_cache(prefs.cache_root(), project.name)
    manifest = state.get_manifest(cache, project.name, root, ADDON_VERSION,
                                  bpy.app.version_string)
    return {
        "project": project, "prefs": prefs, "cache": cache,
        "manifest": manifest, "props": p,
        "job_stem": p.active_job if p.active_job not in ("", "NONE") else "",
        "property_type": p.property_type,
        "use_manual_cube": p.use_manual_cube,
        "manual_cube": p.manual_cube,
        "max_points": int(prefs.max_cube_points),
        "structure": p.structure, "surface": p.surface, "esp": p.esp,
        "charges": p.charges, "fukui": p.fukui, "excited": p.excited,
        "spectrum": p.spectrum, "qtaim": p.qtaim, "nci": p.nci,
        "render": p.render,
    }


def _record_manifest(context, meta: Dict[str, Any]) -> None:
    try:
        data = _context_data(context)
    except BuildError:
        return
    m = data["manifest"]
    p = context.scene.qcr
    project = data["project"]
    m.set_project(project.name, project.root, project.summary())
    prefs = data["prefs"]
    for name in ("orca_plot", "orca_2mkl", "orca_2aim", "orca_mapspc"):
        path = prefs.resolve(name)
        if path:
            m.set_tool(name, path, prefs.orca_version or None)
    if prefs.multiwfn():
        m.set_tool("multiwfn", prefs.multiwfn(), prefs.multiwfn_version or None)
    for key in ("cube", "density_cube", "esp_cube", "rdg_cube", "signed_cube",
                "source"):
        v = meta.get(key)
        if isinstance(v, str) and os.path.isfile(qpaths.extended(v)):
            m.add_source(v, role=key)
    if meta.get("resampling"):
        m.add_operation("grid_resample", dict(meta["resampling"]))
    field = meta.get("field") or {}
    if field.get("expression"):
        m.add_operation("field_combination",
                        {"expression": field["expression"],
                         "kind": field.get("kind"),
                         "resampling": field.get("resampling", [])})
    if meta.get("validation"):
        v = meta["validation"]
        m.add_validation("fukui_compatibility", bool(v.get("ok", True)),
                         "; ".join(v.get("blocking", []) or v.get("warnings", [])),
                         v)
    ph = (meta.get("qtaim") or {}).get("poincare_hopf")
    if ph:
        m.add_validation("poincare_hopf", bool(ph["satisfied"]), ph["message"], ph)
    wt = ((meta.get("surface") or {}).get("watertight")
          or ((meta.get("surface") or {}).get("phases", {})
              .get("positive", {}) or {}).get("watertight"))
    if wt:
        m.add_validation("isosurface_manifold", wt.get("nonmanifold", 0) == 0,
                         "non-manifold edges: %d" % wt.get("nonmanifold", 0), wt)
    m.data.setdefault("last_build", {})
    m.data["last_build"] = {"property": meta.get("property"),
                            "settings": qprops.settings_to_dict(p),
                            "result": _jsonable(meta)}
    state.save_manifest(data["cache"])


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()
                if k not in ("molecule", "bonds", "cps", "nci", "grid")}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (str, int, float, bool)) or obj is None:
        return obj
    return str(obj)


# ---------------------------------------------------------------------------
# Project
# ---------------------------------------------------------------------------
class QCR_OT_scan_project(Operator):
    bl_idname = "qcr.scan_project"
    bl_label = "Scan Project"
    bl_description = ("Inventory the selected calculation folder. The folder is "
                      "only read, never modified")
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        p = context.scene.qcr
        root = qpaths.normalize(bpy.path.abspath(p.project_path))
        if not root or not os.path.isdir(qpaths.extended(root)):
            self.report({"ERROR"}, "Select an existing folder first.")
            return {"CANCELLED"}
        recursive = p.recursive_scan

        def work(progress, cancel):
            progress.report(0.1, "scanning files")
            project = discovery.scan(root, recursive=recursive)
            progress.report(0.9, "classifying")
            return project

        def finish(project):
            state.set_project(root, project)
            p.scanned = True
            p.project_name = project.name
            avail = project.available_capabilities()
            p.scan_summary = ("%d job(s), %d cube(s), %d of %d visualisations "
                              "available" % (len(project.jobs),
                                             len(project.all_cubes()),
                                             len(avail),
                                             len(project.capabilities)))
            ref = project.reference_job()
            if ref is not None:
                p.active_job = ref.stem
            for role, prop in ((discovery.ROLE_REFERENCE, "job_n"),
                               (discovery.ROLE_PLUS, "job_np1"),
                               (discovery.ROLE_MINUS, "job_nm1")):
                found = project.by_role(role)
                if found:
                    try:
                        setattr(p.fukui, prop, found[0].stem)
                    except TypeError:
                        pass
            td = project.tddft_jobs()
            if td:
                try:
                    p.spectrum.job = td[0].stem
                except TypeError:
                    pass
            state.log("INFO", project.report())
            prefs = get_prefs(context)
            if prefs is not None:
                cache = state.get_cache(prefs.cache_root(), project.name)
                m = state.get_manifest(cache, project.name, root, ADDON_VERSION,
                                       bpy.app.version_string)
                m.set_project(project.name, root, project.summary())
                state.save_manifest(cache)
            return p.scan_summary

        if jobs.is_background():
            finish(jobs.run_blocking("Scan project", work))
            return {"FINISHED"}
        if not jobs.submit(context, "Scan project", work, finish):
            self.report({"WARNING"}, "Another job is already running.")
            return {"CANCELLED"}
        return {"FINISHED"}


class QCR_OT_show_report(Operator):
    bl_idname = "qcr.show_report"
    bl_label = "Detected Calculations"
    bl_description = "Show what was found and what each visualisation needs"
    bl_options = {"REGISTER", "INTERNAL"}

    def execute(self, context):
        return {"FINISHED"}

    def invoke(self, context, event):
        return context.window_manager.invoke_props_dialog(self, width=760)

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr
        project = state.get_project(qpaths.normalize(bpy.path.abspath(p.project_path)))
        if project is None:
            layout.label(text="No project scanned.", icon="ERROR")
            return
        box = layout.box()
        box.label(text="Jobs", icon="FILE_FOLDER")
        for j in project.job_list():
            row = box.row()
            row.label(text=j.stem)
            o = j.output
            if o is not None:
                row.label(text="charge %s  mult %s  %s e⁻"
                          % (o.charge, o.multiplicity, o.n_electrons))
                row.label(text=o.level_of_theory())
            row.label(text=j.role if j.role != discovery.ROLE_OTHER else "")
        box = layout.box()
        box.label(text="Visualisations", icon="RESTRICT_RENDER_OFF")
        for c in project.capability_list():
            row = box.row()
            icon = {"ready": "CHECKMARK", "can be generated": "PLUS"}.get(
                c.status(), "X")
            row.label(text=c.label, icon=icon)
            row.label(text=c.explain())


class QCR_OT_open_folder(Operator):
    bl_idname = "qcr.open_folder"
    bl_label = "Open Folder"
    bl_options = {"REGISTER", "INTERNAL"}

    target: StringProperty(default="cache")

    def execute(self, context):
        prefs = get_prefs(context)
        p = context.scene.qcr
        if self.target == "cache" and prefs is not None:
            path = prefs.cache_root()
        elif self.target == "output":
            path = qpaths.normalize(bpy.path.abspath(p.render.output_dir)) \
                if p.render.output_dir else (prefs.cache_root() if prefs else "")
        else:
            path = qpaths.normalize(bpy.path.abspath(p.project_path))
        if not path or not os.path.isdir(qpaths.extended(path)):
            self.report({"WARNING"}, "Folder does not exist: %s" % path)
            return {"CANCELLED"}
        bpy.ops.wm.path_open(filepath=path)
        return {"FINISHED"}


class QCR_OT_cache_purge_stale(Operator):
    bl_idname = "qcr.cache_purge_stale"
    bl_label = "Purge Stale"
    bl_description = "Delete cached files whose sources have changed"
    bl_options = {"REGISTER", "INTERNAL"}

    def execute(self, context):
        prefs = get_prefs(context)
        p = context.scene.qcr
        if prefs is None:
            return {"CANCELLED"}
        name = p.project_name or "project"
        cache = state.get_cache(prefs.cache_root(), name)
        n = cache.purge_stale()
        self.report({"INFO"}, "Removed %d stale entr%s."
                    % (n, "y" if n == 1 else "ies"))
        return {"FINISHED"}


class QCR_OT_cache_clear(Operator):
    bl_idname = "qcr.cache_clear"
    bl_label = "Clear Cache"
    bl_description = "Delete every generated file for this project"
    bl_options = {"REGISTER", "INTERNAL"}

    def invoke(self, context, event):
        return context.window_manager.invoke_confirm(self, event)

    def execute(self, context):
        prefs = get_prefs(context)
        p = context.scene.qcr
        if prefs is None:
            return {"CANCELLED"}
        cache = state.get_cache(prefs.cache_root(), p.project_name or "project")
        n = cache.clear()
        cache.cleanup_workdir()
        state.CUBES.clear()
        self.report({"INFO"}, "Deleted %d cached file(s)." % n)
        return {"FINISHED"}


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
class QCR_OT_build(Operator):
    bl_idname = "qcr.build"
    bl_label = "Build"
    bl_description = "Build the selected visualisation in the scene"
    bl_options = {"REGISTER", "UNDO"}

    resolution: EnumProperty(
        items=[("PREVIEW", "Preview", ""), ("FULL", "Full", "")],
        default="PREVIEW")

    def execute(self, context):
        p = context.scene.qcr
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}

        prop_type = p.property_type
        if prop_type == "SPECTRUM":
            return bpy.ops.qcr.build_spectrum()

        previous = p.surface.resolution
        p.surface.resolution = self.resolution
        prepare = builder.PREPARERS.get(prop_type)
        build_fn = scene_builder.BUILDERS.get(prop_type)
        if prepare is None or build_fn is None:
            self.report({"ERROR"}, "Unsupported property: %s" % prop_type)
            return {"CANCELLED"}

        label = "%s (%s)" % (prop_type.replace("_", " ").title(),
                             self.resolution.lower())

        def work(progress, cancel):
            progress.report(0.05, "loading data")
            return prepare(data, progress, cancel)

        def finish(payload):
            meta = build_fn(context, p, payload)
            meta["resolution"] = self.resolution
            _record_manifest(context, meta)
            surf = meta.get("surface") or {}
            phases = surf.get("phases") or {}
            nf = surf.get("n_faces")
            if nf is None:
                nf = sum(ph.get("n_faces", 0) for ph in phases.values()
                         if isinstance(ph, dict))
            return "%s built (%s, %s triangles)" % (
                prop_type.title(), self.resolution.lower(), f"{nf:,}")

        if jobs.is_background():
            try:
                finish(jobs.run_blocking(label, work))
            finally:
                p.surface.resolution = previous
            return {"FINISHED"}

        def restore(_exc=None):
            p.surface.resolution = previous

        def finish_and_restore(payload):
            try:
                return finish(payload)
            finally:
                restore()

        if not jobs.submit(context, label, work, finish_and_restore,
                           on_error=restore):
            p.surface.resolution = previous
            self.report({"WARNING"}, "Another job is already running.")
            return {"CANCELLED"}
        return {"FINISHED"}


class QCR_OT_clear_scene(Operator):
    bl_idname = "qcr.clear_scene"
    bl_label = "Clear Figure"
    bl_description = "Remove every object this add-on created"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        scene_builder.clear_figure()
        build_structure.clear_collection(scene_setup.LIGHT_COLLECTION)
        from . import materials as _m
        _m.clear_qcr_materials()
        self.report({"INFO"}, "Figure cleared.")
        return {"FINISHED"}


class QCR_OT_set_orbital(Operator):
    bl_idname = "qcr.set_orbital"
    bl_label = "Set Orbital"
    bl_options = {"REGISTER", "INTERNAL"}

    which: StringProperty(default="HOMO")

    def execute(self, context):
        p = context.scene.qcr
        mapping = {"HOMO": ("HOMO", 0), "LUMO": ("LUMO", 0),
                   "HOMO-1": ("HOMO", -1), "LUMO+1": ("LUMO", 1)}
        rel, off = mapping.get(self.which, ("HOMO", 0))
        p.orbital_relative = rel
        p.orbital_offset = off
        p.property_type = "ORBITAL"
        return {"FINISHED"}


class QCR_OT_style_preset(Operator):
    bl_idname = "qcr.style_preset"
    bl_label = "Apply Style Preset"
    bl_description = "Set the structure and surface appearance in one step"
    bl_options = {"REGISTER", "UNDO"}

    preset: EnumProperty(
        name="Preset", default="CHEMCRAFT",
        items=[
            ("CHEMCRAFT", "Chemcraft / GaussView",
             "Black carbon, large white hydrogens, element labels on the "
             "atoms, orange/green orbital phases -- the look of most "
             "published orbital figures"),
            ("JMOL", "Jmol default",
             "Grey carbon, red/blue phases, no labels"),
            ("COLORBLIND", "Colourblind-safe",
             "Blue/orange phases and a colourblind-safe map for every "
             "coloured property"),
            ("PRESENTATION", "Dark presentation",
             "Dark background, lightened palette, larger labels"),
        ])

    def invoke(self, context, event):
        return context.window_manager.invoke_props_dialog(self, width=420)

    def draw(self, context):
        self.layout.prop(self, "preset", expand=True)

    def execute(self, context):
        p = context.scene.qcr
        s, surf, r = p.structure, p.surface, p.render

        if self.preset == "CHEMCRAFT":
            s.palette = "chemcraft"
            s.material_style = "GLOSSY"
            s.material_roughness = -1.0
            s.atom_opacity = 1.0
            r.light_contrast = 0.55
            s.style = "BALL_STICK"
            s.atom_scale = 0.32
            s.bond_radius = 0.075
            s.hydrogen_scale = 1.45
            s.show_hydrogens = True
            s.split_bond_colors = True
            s.show_labels = True
            s.label_mode = "ELEMENT"
            s.label_placement = "ON_ATOM"
            s.label_color_mode = "AUTO"
            s.atom_label_size = 0.20
            s.hide_hydrogen_labels = False
            surf.phase_preset = "orange_green"
            surf.material = "TRANSLUCENT"
            surf.opacity_positive = 0.62
            surf.opacity_negative = 0.62
            r.background = "WHITE"
            r.view_transform = "STANDARD"
            r.camera_type = "ORTHO"
            r.show_legend = True
            r.show_phase_legend = False
            r.use_ao = True
            r.ao_distance = 0.8
            # The reference figures have no outline; their hydrogens read
            # because of the lighting angle, so set that instead.
            r.outline = False
            r.lighting = "STUDIO"
            r.key_azimuth = -32.0
            r.key_elevation = 38.0
            message = ("Chemcraft style applied. Set a Title such as 'HOMO' "
                       "in Colours and Legend.")

        elif self.preset == "JMOL":
            s.palette = "jmol"
            s.material_style = "PLASTIC"
            s.material_roughness = -1.0
            r.light_contrast = 0.0
            s.hydrogen_scale = 1.0
            s.show_labels = False
            surf.phase_preset = "classic"
            surf.material = "SOLID"
            surf.opacity_positive = 1.0
            surf.opacity_negative = 1.0
            r.background = "WHITE"
            r.show_phase_legend = True
            r.outline = False
            r.key_azimuth = -30.0
            r.key_elevation = 35.0
            message = "Jmol style applied."

        elif self.preset == "COLORBLIND":
            surf.phase_preset = "blue_orange"
            p.esp.colormap = "coolwarm_cb"
            p.charges.colormap = "coolwarm_cb"
            p.fukui.colormap = "coolwarm_cb"
            p.nci.colormap = "nci_cb"
            p.qtaim.colormap = "viridis"
            message = ("Colourblind-safe palettes applied to phases, ESP, "
                       "charges, Fukui, NCI and QTAIM.")

        else:  # PRESENTATION
            s.palette = "dark_background"
            s.material_style = "GLOSSY"
            r.light_contrast = 0.4
            s.show_labels = True
            s.atom_label_size = 0.22
            r.background = "DARK"
            r.lighting = "RIM"
            surf.material = "SOLID"
            message = "Dark presentation style applied."

        self.report({"INFO"}, message)
        return {"FINISHED"}


class QCR_OT_lock_orientation(Operator):
    bl_idname = "qcr.lock_orientation"
    bl_label = "Lock Current Orientation"
    bl_description = ("Store the orientation currently in use so every compound "
                      "in a series is drawn from the same viewpoint")
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        p = context.scene.qcr
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}
        mol = builder.molecule_from_project(data["project"], data["job_stem"])
        _, orient = builder.oriented(mol, p.structure)
        flat = [v for row in orient["matrix"] for v in row]
        p.structure.locked_matrix = flat
        p.structure.orientation = "LOCKED"
        p.structure.lock_orientation = True
        self.report({"INFO"}, "Orientation locked.")
        return {"FINISHED"}


# ---------------------------------------------------------------------------
# External generation
# ---------------------------------------------------------------------------
class QCR_OT_generate(Operator):
    bl_idname = "qcr.generate"
    bl_label = "Generate"
    bl_description = "Run the external tool needed for this analysis"
    bl_options = {"REGISTER"}

    kind: EnumProperty(
        items=[("CUBE", "Cube", ""), ("QTAIM", "QTAIM", ""),
               ("NCI", "NCI", ""), ("WFN", "Wavefunction", ""),
               ("MOLDEN", "Molden", "")], default="CUBE")

    def invoke(self, context, event):
        prefs = get_prefs(context)
        if prefs is not None and prefs.confirm_generation:
            return context.window_manager.invoke_confirm(self, event)
        return self.execute(context)

    def execute(self, context):
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}
        p = context.scene.qcr
        project, prefs, cache = data["project"], data["prefs"], data["cache"]
        manifest = data["manifest"]
        kind = self.kind
        job_stem = data["job_stem"]

        def work(progress, cancel):
            job = project.job(job_stem) or project.reference_job()
            if kind == "CUBE":
                idx = operator = None
                if p.property_type == "ORBITAL":
                    idx, operator, _ = builder.resolve_orbital_index(p, job)
                ck = {"ORBITAL": "mo", "DENSITY": "density",
                      "SPIN_DENSITY": "spin_density"}.get(p.property_type, "density")
                path = builder.obtain_cube(ck, project, job, prefs, cache,
                                           progress, cancel, orbital=idx,
                                           operator=operator or 0,
                                           manifest=manifest)
                return {"message": "Generated %s" % os.path.basename(path),
                        "paths": [path]}

            if kind in ("WFN", "QTAIM"):
                wfn = job.wavefunction_path if job else None
                if wfn is None or not wfn.lower().endswith((".wfn", ".wfx")):
                    exe = prefs.resolve("orca_2aim")
                    ok, why = qtools.validate_executable(exe)
                    if not ok:
                        raise BuildError("orca_2aim is required (%s)." % why)
                    if job is None or not job.gbw_path:
                        raise BuildError("No .gbw file to convert.")
                    progress.report(0.2, "running orca_2aim")
                    wfn, run = qtools.run_orca_2aim(
                        exe, job.gbw_path, cache.workdir("orca_2aim"),
                        cancel=cancel)
                    manifest.add_command(run, purpose="produce .wfn for QTAIM")
                if kind == "WFN":
                    return {"message": "Wrote %s" % os.path.basename(wfn),
                            "paths": [wfn]}
                exe = prefs.multiwfn()
                ok, why = qtools.validate_executable(exe)
                if not ok:
                    raise BuildError("Multiwfn is required (%s)." % why)
                progress.report(0.4, "Multiwfn topology analysis")
                m = qtools.Multiwfn(exe, prefs.multiwfn_version or None,
                                    timeout=prefs.timeout_seconds())
                wd = cache.workdir("qtaim")
                run = m.qtaim_topology(wfn, wd, cancel=cancel,
                                       on_line=lambda l: progress.report(
                                           None, l[:60]) if "CP" in l else None)
                manifest.add_command(run, purpose="QTAIM topology analysis")
                return {"message": "QTAIM analysis complete",
                        "paths": list(run.outputs), "rescan": True}

            if kind == "NCI":
                exe = prefs.multiwfn()
                ok, why = qtools.validate_executable(exe)
                if not ok:
                    raise BuildError("Multiwfn is required (%s)." % why)
                wfn = job.wavefunction_path if job else None
                if wfn is None:
                    raise BuildError(
                        "No wavefunction file (.wfn/.wfx/.molden.input) for "
                        "this job. Generate one first.")
                progress.report(0.3, "Multiwfn NCI analysis")
                m = qtools.Multiwfn(exe, prefs.multiwfn_version or None,
                                    timeout=prefs.timeout_seconds())
                wd = cache.workdir("nci")
                run = m.nci_analysis(wfn, wd, cancel=cancel)
                manifest.add_command(run, purpose="NCI/RDG analysis")
                return {"message": "NCI cubes written to the cache",
                        "paths": list(run.outputs), "rescan": True}

            if kind == "MOLDEN":
                exe = prefs.resolve("orca_2mkl")
                ok, why = qtools.validate_executable(exe)
                if not ok:
                    raise BuildError("orca_2mkl is required (%s)." % why)
                if job is None or not job.gbw_path:
                    raise BuildError("No .gbw file to convert.")
                out, run = qtools.run_orca_2mkl(
                    exe, job.gbw_path, cache.workdir("orca_2mkl"), cancel=cancel)
                manifest.add_command(run, purpose="write Molden file")
                return {"message": "Wrote %s" % os.path.basename(out),
                        "paths": [out]}
            raise BuildError("Unknown generation kind %r" % kind)

        def finish(result):
            for path in result.get("paths", []):
                manifest.add_artifact(path, kind.lower())
            state.save_manifest(cache)
            if result.get("rescan"):
                bpy.ops.qcr.scan_project()
            return result["message"]

        if jobs.is_background():
            finish(jobs.run_blocking("Generate %s" % kind, work))
            return {"FINISHED"}
        if not jobs.submit(context, "Generate %s" % kind, work, finish):
            self.report({"WARNING"}, "Another job is already running.")
            return {"CANCELLED"}
        return {"FINISHED"}


# ---------------------------------------------------------------------------
# Spectrum
# ---------------------------------------------------------------------------
class QCR_OT_build_spectrum(Operator):
    bl_idname = "qcr.build_spectrum"
    bl_label = "Build Spectrum"
    bl_description = "Broaden the TD-DFT transitions and export the figure"
    bl_options = {"REGISTER"}

    def execute(self, context):
        p = context.scene.qcr
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}
        s = p.spectrum
        cache = data["cache"]
        manifest = data["manifest"]
        outdir = qpaths.normalize(bpy.path.abspath(p.render.output_dir)) \
            if p.render.output_dir else os.path.join(cache.directory, "figures")

        def work(progress, cancel):
            payload = builder.prepare_spectrum(data, progress, cancel)
            spec = payload["spectrum"]
            stem = qpaths.sanitize_component(
                "%s_UVVis_%s%g" % (data["project"].name, s.shape[:4], s.fwhm))
            written = []
            if s.export_csv:
                csv_path = qpaths.unique_path(outdir, stem, ".csv",
                                              p.render.overwrite)
                qspectra.to_csv(spec, csv_path)
                written.append(csv_path)
            if s.export_svg:
                fig = svgplot.spectrum_figure(
                    spec, title=data["project"].name,
                    show_sticks=s.show_sticks, fill=s.fill_curve,
                    width_mm=s.width_mm, height_mm=s.height_mm,
                    font_pt=s.font_pt,
                    x_range=None if s.auto_range else (s.x_min, s.x_max))
                svg_path = qpaths.unique_path(outdir, stem, ".svg",
                                              p.render.overwrite)
                fig.save(svg_path)
                written.append(svg_path)
            payload["written"] = written
            payload["outdir"] = outdir
            return payload

        def finish(payload):
            spec = payload["spectrum"]
            for path in payload["written"]:
                manifest.add_artifact(path, "spectrum",
                                      sources=[payload["source"]],
                                      settings=spec.settings)
            manifest.add_source(payload["source"], "tddft_output")
            manifest.add_figure(payload["written"][0] if payload["written"]
                                else "", "SPECTRUM", spec.settings,
                                sources=[payload["source"]])
            state.save_manifest(cache)
            lm = spec.lambda_max()
            state.log("INFO", "Spectrum: %d transitions, λmax %.1f %s"
                      % (len(spec.transitions), lm or 0.0, spec.axis))
            return "Spectrum written to %s (λmax %.1f %s)" % (
                payload["outdir"], lm or 0.0,
                "nm" if spec.axis == "nm" else spec.axis)

        if jobs.is_background():
            finish(jobs.run_blocking("Spectrum", work))
            return {"FINISHED"}
        if not jobs.submit(context, "Spectrum", work, finish):
            self.report({"WARNING"}, "Another job is already running.")
            return {"CANCELLED"}
        return {"FINISHED"}


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------
class QCR_OT_export_table(Operator):
    bl_idname = "qcr.export_table"
    bl_label = "Export Table"
    bl_description = "Write the numeric data behind the current figure to CSV"
    bl_options = {"REGISTER"}

    kind: EnumProperty(items=[("CHARGES", "Charges", ""), ("FUKUI", "Fukui", ""),
                              ("QTAIM", "QTAIM", ""), ("NCI", "NCI", "")],
                       default="CHARGES")

    def execute(self, context):
        p = context.scene.qcr
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}
        cache = data["cache"]
        outdir = qpaths.normalize(bpy.path.abspath(p.render.output_dir)) \
            if p.render.output_dir else os.path.join(cache.directory, "tables")
        project = data["project"]
        rows: List[Dict[str, Any]] = []
        name = self.kind.lower()

        try:
            if self.kind == "CHARGES":
                mol = builder.molecule_from_project(project, data["job_stem"])
                schemes: Dict[str, np.ndarray] = {}
                job = project.job(data["job_stem"]) or project.reference_job()
                if job is not None and job.output is not None:
                    schemes = dict(job.output.charges)
                if not schemes:
                    raise BuildError("No charges available.")
                for i in range(mol.natoms):
                    row = {"index": i + 1,
                           "element": elements.symbol(int(mol.numbers[i]))}
                    for k, v in sorted(schemes.items()):
                        row[k] = float(v[i]) if i < v.size else ""
                    rows.append(row)
            elif self.kind == "FUKUI":
                payload = builder._prepare_fukui_condensed(
                    data, jobs.Progress(), qtools.CancelToken())
                mol = payload["molecule"]
                vals = payload["values"]
                for i in range(mol.natoms):
                    rows.append({"index": i + 1,
                                 "element": elements.symbol(int(mol.numbers[i])),
                                 payload["kind"]: float(vals[i])})
            elif self.kind == "QTAIM":
                cpprop = project.multiwfn.get("cpprop")
                if not cpprop:
                    raise BuildError("No CPprop.txt in this project.")
                coll = mw.parse_cpprop(cpprop)
                mol = builder.molecule_from_project(project, data["job_stem"])
                coll.assign_bcp_atoms(mol.numbers, mol.coords)
                rows = build_qtaim.properties_table(coll, mol)
            else:
                payload = builder.prepare_nci(data, jobs.Progress(),
                                              qtools.CancelToken())
                vols = qnci.volume_by_band(payload["nci"], p.nci.rdg_isovalue,
                                           p.nci.density_cutoff)
                rows = [{"band": k, "volume_ang3": v} for k, v in vols.items()]
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}

        if not rows:
            self.report({"WARNING"}, "Nothing to export.")
            return {"CANCELLED"}
        path = qpaths.unique_path(outdir, "%s_%s" % (project.name, name), ".csv",
                                  p.render.overwrite)
        keys: List[str] = []
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with open(qpaths.extended(path), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(",".join(keys) + "\n")
            for r in rows:
                fh.write(",".join(_csv_cell(r.get(k, "")) for k in keys) + "\n")
        data["manifest"].add_artifact(path, "table_%s" % name)
        state.save_manifest(cache)
        self.report({"INFO"}, "Wrote %s" % path)
        return {"FINISHED"}


def _csv_cell(v) -> str:
    if v is None:
        return ""
    s = str(v)
    if "," in s or '"' in s:
        return '"%s"' % s.replace('"', '""')
    return s


class QCR_OT_export_nci_scatter(Operator):
    bl_idname = "qcr.export_nci_scatter"
    bl_label = "Export RDG Scatter"
    bl_description = "Write the RDG vs sign(λ₂)ρ scatter plot as SVG"
    bl_options = {"REGISTER"}

    def execute(self, context):
        p = context.scene.qcr
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}
        cache = data["cache"]
        outdir = qpaths.normalize(bpy.path.abspath(p.render.output_dir)) \
            if p.render.output_dir else os.path.join(cache.directory, "figures")

        def work(progress, cancel):
            payload = builder.prepare_nci(data, progress, cancel)
            progress.report(0.7, "sampling")
            x, y = qnci.scatter_data(payload["nci"],
                                     rdg_max=p.nci.scatter_rdg_max)
            cmap = colormaps.get(p.nci.colormap).sample(64)
            fig = svgplot.nci_scatter_figure(
                x, y, cmap, p.nci.vmin, p.nci.vmax,
                title=data["project"].name, rdg_max=p.nci.scatter_rdg_max)
            path = qpaths.unique_path(outdir, "%s_NCI_scatter"
                                      % data["project"].name, ".svg",
                                      p.render.overwrite)
            fig.save(path)
            return {"path": path, "n": int(x.size)}

        def finish(res):
            data["manifest"].add_artifact(res["path"], "nci_scatter")
            state.save_manifest(cache)
            return "Wrote %s (%d points)" % (os.path.basename(res["path"]),
                                             res["n"])

        if jobs.is_background():
            finish(jobs.run_blocking("NCI scatter", work))
            return {"FINISHED"}
        if not jobs.submit(context, "NCI scatter", work, finish):
            self.report({"WARNING"}, "Another job is already running.")
            return {"CANCELLED"}
        return {"FINISHED"}


class QCR_OT_save_manifest(Operator):
    bl_idname = "qcr.save_manifest"
    bl_label = "Save Manifest"
    bl_description = "Write the provenance manifest for this project"
    bl_options = {"REGISTER"}

    def execute(self, context):
        try:
            data = _context_data(context)
        except BuildError as exc:
            self.report({"ERROR"}, str(exc))
            return {"CANCELLED"}
        path = state.save_manifest(data["cache"])
        self.report({"INFO"}, "Manifest written to %s" % path)
        return {"FINISHED"}


CLASSES = (
    QCR_OT_scan_project, QCR_OT_show_report, QCR_OT_open_folder,
    QCR_OT_cache_purge_stale, QCR_OT_cache_clear, QCR_OT_build,
    QCR_OT_clear_scene, QCR_OT_set_orbital, QCR_OT_style_preset,
    QCR_OT_lock_orientation,
    QCR_OT_generate, QCR_OT_build_spectrum, QCR_OT_export_table,
    QCR_OT_export_nci_scatter, QCR_OT_save_manifest,
)
