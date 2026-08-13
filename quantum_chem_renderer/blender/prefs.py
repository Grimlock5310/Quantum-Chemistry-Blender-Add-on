"""Add-on preferences: external tool paths, cache location, defaults."""

from __future__ import annotations

import os

import bpy
from bpy.props import (BoolProperty, EnumProperty, FloatProperty, IntProperty,
                       StringProperty)
from bpy.types import AddonPreferences, Operator

from ..qcr import paths as qpaths
from ..qcr import tools

ADDON_PACKAGE = __package__.rsplit(".", 1)[0]


def get_prefs(context=None):
    """Return this add-on's preferences, or ``None`` if it is not registered."""
    ctx = context or bpy.context
    try:
        return ctx.preferences.addons[ADDON_PACKAGE].preferences
    except (KeyError, AttributeError):
        return None


def default_cache_dir() -> str:
    base = bpy.utils.user_resource("DATAFILES", path="quantum_chem_renderer",
                                   create=False)
    return base or os.path.join(os.path.expanduser("~"),
                                "QuantumChemistryRenderer")


class QCR_Preferences(AddonPreferences):
    bl_idname = ADDON_PACKAGE

    # -- external tools ---------------------------------------------------
    orca_dir: StringProperty(
        name="ORCA folder",
        description="Folder containing orca.exe and the orca_* utilities. "
                    "ORCA is not bundled and must be installed separately "
                    "under its own licence",
        subtype="DIR_PATH", default="")
    orca_plot_path: StringProperty(
        name="orca_plot", description="Path to orca_plot (generates cube files "
        "from a .gbw). Leave empty to use the one in the ORCA folder",
        subtype="FILE_PATH", default="")
    orca_2mkl_path: StringProperty(
        name="orca_2mkl", description="Path to orca_2mkl (writes Molden files)",
        subtype="FILE_PATH", default="")
    orca_2aim_path: StringProperty(
        name="orca_2aim", description="Path to orca_2aim (writes .wfn files for "
        "QTAIM analysis)", subtype="FILE_PATH", default="")
    orca_mapspc_path: StringProperty(
        name="orca_mapspc", description="Path to orca_mapspc (broadens spectra)",
        subtype="FILE_PATH", default="")
    multiwfn_path: StringProperty(
        name="Multiwfn", description="Path to the Multiwfn executable. Multiwfn "
        "is not bundled and must be installed separately",
        subtype="FILE_PATH", default="")
    vmd_path: StringProperty(
        name="VMD (optional)", description="Optional external viewer used only "
        "for cross-checking results", subtype="FILE_PATH", default="")

    orca_version: StringProperty(name="ORCA version", default="")
    multiwfn_version: StringProperty(name="Multiwfn version", default="")

    # -- storage ----------------------------------------------------------
    cache_dir: StringProperty(
        name="Cache folder",
        description="Where generated cubes, spectra and manifests are written. "
                    "Original calculation folders are never modified",
        subtype="DIR_PATH", default="")
    cache_limit_gb: FloatProperty(
        name="Cache size warning (GB)", default=20.0, min=0.0, max=1000.0,
        description="Warn when the cache exceeds this size")

    # -- limits -----------------------------------------------------------
    max_cube_points: IntProperty(
        name="Max cube points", default=40_000_000, min=1_000_000,
        max=400_000_000,
        description="Refuse to load cubes larger than this many voxels")
    preview_points: IntProperty(
        name="Preview target points", default=2_500_000, min=100_000,
        max=50_000_000,
        description="Cube resolution previews are decimated to")
    external_timeout_min: FloatProperty(
        name="External tool timeout (min)", default=60.0, min=1.0, max=1440.0,
        description="Abort an external program that runs longer than this")
    default_grid_points: IntProperty(
        name="Default cube grid", default=80, min=20, max=400,
        description="Grid intervals passed to orca_plot when generating cubes")

    # -- behaviour --------------------------------------------------------
    confirm_generation: BoolProperty(
        name="Confirm before running external tools", default=True,
        description="Ask before launching ORCA utilities or Multiwfn")
    auto_detect_on_register: BoolProperty(
        name="Auto-detect tools on start", default=True)
    verbose_log: BoolProperty(name="Verbose log", default=False)

    ui_tab: EnumProperty(
        name="Tab", items=[("TOOLS", "External Tools", ""),
                           ("STORAGE", "Storage", ""),
                           ("LIMITS", "Limits", "")], default="TOOLS")

    # -- resolution helpers ----------------------------------------------
    def resolve(self, utility: str) -> str:
        """Absolute path for an ORCA utility, honouring explicit overrides."""
        explicit = {
            "orca_plot": self.orca_plot_path,
            "orca_2mkl": self.orca_2mkl_path,
            "orca_2aim": self.orca_2aim_path,
            "orca_mapspc": self.orca_mapspc_path,
        }.get(utility, "")
        if explicit:
            return qpaths.normalize(bpy.path.abspath(explicit))
        if self.orca_dir:
            p = tools.orca_utility(qpaths.normalize(bpy.path.abspath(self.orca_dir)),
                                   utility)
            if p:
                return p
        return ""

    def multiwfn(self) -> str:
        return qpaths.normalize(bpy.path.abspath(self.multiwfn_path)) \
            if self.multiwfn_path else ""

    def cache_root(self) -> str:
        p = self.cache_dir or default_cache_dir()
        return qpaths.normalize(bpy.path.abspath(p))

    def timeout_seconds(self) -> float:
        return float(self.external_timeout_min) * 60.0

    def tool_status(self):
        """(name, path, ok, message) for every configured tool."""
        rows = []
        for name in ("orca_plot", "orca_2mkl", "orca_2aim", "orca_mapspc"):
            p = self.resolve(name)
            ok, msg = tools.validate_executable(p)
            rows.append((name, p, ok, msg))
        p = self.multiwfn()
        ok, msg = tools.validate_executable(p)
        rows.append(("Multiwfn", p, ok, msg))
        if self.vmd_path:
            p = qpaths.normalize(bpy.path.abspath(self.vmd_path))
            ok, msg = tools.validate_executable(p)
            rows.append(("VMD", p, ok, msg))
        return rows

    # -- UI ---------------------------------------------------------------
    def draw(self, context):
        layout = self.layout
        row = layout.row()
        row.prop(self, "ui_tab", expand=True)

        if self.ui_tab == "TOOLS":
            box = layout.box()
            box.label(text="ORCA and Multiwfn are separate programs under their "
                           "own licences and are not distributed with this "
                           "add-on.", icon="INFO")
            col = box.column(align=True)
            col.prop(self, "orca_dir")
            sub = col.column(align=True)
            sub.prop(self, "orca_plot_path")
            sub.prop(self, "orca_2mkl_path")
            sub.prop(self, "orca_2aim_path")
            sub.prop(self, "orca_mapspc_path")
            box.separator()
            box.prop(self, "multiwfn_path")
            box.prop(self, "vmd_path")

            row = box.row(align=True)
            row.operator("qcr.detect_tools", icon="VIEWZOOM")
            row.operator("qcr.validate_tools", icon="CHECKMARK")

            status = self.tool_status()
            sbox = layout.box()
            sbox.label(text="Status")
            for name, path, ok, msg in status:
                r = sbox.row()
                r.label(text=name, icon="CHECKMARK" if ok else "ERROR")
                r.label(text=(path or "not configured") if ok else
                        "%s (%s)" % (path or "not configured", msg))
            if self.orca_version or self.multiwfn_version:
                r = sbox.row()
                r.label(text="Detected versions:  ORCA %s   Multiwfn %s"
                        % (self.orca_version or "?", self.multiwfn_version or "?"))

        elif self.ui_tab == "STORAGE":
            box = layout.box()
            box.prop(self, "cache_dir")
            box.label(text="In use: %s" % self.cache_root(), icon="FILE_FOLDER")
            box.prop(self, "cache_limit_gb")
            row = box.row(align=True)
            row.operator("qcr.cache_purge_stale", icon="TRASH")
            row.operator("qcr.cache_clear", icon="X")
            box.label(text="Source calculation folders are only ever read.",
                      icon="LOCKED")
        else:
            box = layout.box()
            box.prop(self, "max_cube_points")
            box.prop(self, "preview_points")
            box.prop(self, "default_grid_points")
            box.prop(self, "external_timeout_min")
            box.prop(self, "confirm_generation")
            box.prop(self, "auto_detect_on_register")
            box.prop(self, "verbose_log")
            box.operator("qcr.restore_defaults", icon="LOOP_BACK")


class QCR_OT_detect_tools(Operator):
    bl_idname = "qcr.detect_tools"
    bl_label = "Auto-detect"
    bl_description = "Search common installation locations for ORCA and Multiwfn"
    bl_options = {"REGISTER", "INTERNAL"}

    def execute(self, context):
        prefs = get_prefs(context)
        if prefs is None:
            self.report({"ERROR"}, "Add-on preferences unavailable.")
            return {"CANCELLED"}
        found = []
        if not prefs.orca_dir:
            d = tools.detect_orca_directory()
            if d:
                prefs.orca_dir = d
                found.append("ORCA: %s" % d)
        if not prefs.multiwfn_path:
            m = tools.detect_multiwfn()
            if m:
                prefs.multiwfn_path = m
                found.append("Multiwfn: %s" % m)
        if not prefs.vmd_path:
            v = tools.detect_vmd()
            if v:
                prefs.vmd_path = v
                found.append("VMD: %s" % v)
        if not prefs.cache_dir:
            prefs.cache_dir = default_cache_dir()
        if found:
            self.report({"INFO"}, "Found -- " + "; ".join(found))
        else:
            self.report({"WARNING"},
                        "Nothing detected automatically. Set the paths by hand.")
        return {"FINISHED"}


class QCR_OT_validate_tools(Operator):
    bl_idname = "qcr.validate_tools"
    bl_label = "Validate"
    bl_description = ("Check that each configured program exists and can be "
                      "started, and record its version")
    bl_options = {"REGISTER", "INTERNAL"}

    def execute(self, context):
        prefs = get_prefs(context)
        if prefs is None:
            return {"CANCELLED"}
        problems = []
        for name, path, ok, msg in prefs.tool_status():
            if not ok and path:
                problems.append("%s: %s" % (name, msg))
        if prefs.orca_dir:
            v = tools.orca_version(qpaths.normalize(bpy.path.abspath(prefs.orca_dir)))
            prefs.orca_version = ".".join(str(x) for x in v) if v else ""
        mw = prefs.multiwfn()
        if mw:
            prefs.multiwfn_version = tools.multiwfn_version(mw) or \
                (tools.version_from_path(mw) or "")
        if problems:
            self.report({"WARNING"}, "; ".join(problems[:3]))
        else:
            self.report({"INFO"}, "All configured tools validated.")
        return {"FINISHED"}


class QCR_OT_restore_defaults(Operator):
    bl_idname = "qcr.restore_defaults"
    bl_label = "Restore Default Limits"
    bl_options = {"REGISTER", "INTERNAL"}

    def execute(self, context):
        prefs = get_prefs(context)
        if prefs is None:
            return {"CANCELLED"}
        for name in ("max_cube_points", "preview_points", "default_grid_points",
                     "external_timeout_min", "confirm_generation",
                     "auto_detect_on_register", "verbose_log",
                     "cache_limit_gb"):
            prefs.property_unset(name)
        self.report({"INFO"}, "Limits restored to defaults.")
        return {"FINISHED"}


CLASSES = (QCR_Preferences, QCR_OT_detect_tools, QCR_OT_validate_tools,
           QCR_OT_restore_defaults)
