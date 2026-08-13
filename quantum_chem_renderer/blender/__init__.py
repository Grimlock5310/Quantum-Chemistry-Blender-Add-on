"""Blender-facing layer: registration of every class in one place."""

from __future__ import annotations

import bpy

from . import jobs, ops, ops_render, prefs, props, state, ui

MODULES = (prefs, props, jobs, ops, ops_render, ui)


def register() -> None:
    for module in MODULES:
        for cls in getattr(module, "CLASSES", ()):
            bpy.utils.register_class(cls)
    props.register_scene_props()

    p = prefs.get_prefs()
    if p is not None and p.auto_detect_on_register:
        _autodetect(p)
    state.log("INFO", "Quantum Chemistry Renderer registered (Blender %s)."
              % bpy.app.version_string)


def unregister() -> None:
    props.unregister_scene_props()
    for module in reversed(MODULES):
        for cls in reversed(getattr(module, "CLASSES", ())):
            try:
                bpy.utils.unregister_class(cls)
            except RuntimeError:
                pass
    state.clear_all()


def _autodetect(p) -> None:
    """Best-effort tool discovery at registration; never blocks or raises."""
    from ..qcr import tools
    try:
        if not p.orca_dir:
            d = tools.detect_orca_directory()
            if d:
                p.orca_dir = d
                state.log("INFO", "Detected ORCA at %s" % d)
        if not p.multiwfn_path:
            m = tools.detect_multiwfn()
            if m:
                p.multiwfn_path = m
                state.log("INFO", "Detected Multiwfn at %s" % m)
        if not p.cache_dir:
            p.cache_dir = prefs.default_cache_dir()
    except Exception as exc:                       # noqa: BLE001
        state.log("WARNING", "Tool auto-detection failed: %s" % exc)
