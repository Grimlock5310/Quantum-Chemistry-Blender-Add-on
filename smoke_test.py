"""Blender background smoke test.

Run:

    "C:\\Program Files\\Blender Foundation\\Blender 5.0\\blender.exe" ^
        --background --factory-startup ^
        --python smoke_test.py -- --project "C:\\path\\to\\PdL1" --outdir "C:\\path\\to\\out"

What it does
------------
1. installs the built ZIP as an extension and enables it,
2. scans the given project folder,
3. builds the molecular structure,
4. builds an isosurface (HOMO if available, otherwise the electron density),
5. builds an ESP-mapped surface and a QTAIM scene when the data allow,
6. writes a UV/Vis spectrum (CSV + SVG),
7. renders a PNG and saves the .blend,
8. prints a PASS/FAIL summary and exits non-zero on failure.

Everything runs through the same operators the UI uses, so a pass means the
add-on works end to end, not merely that its modules import.
"""

from __future__ import annotations

import os
import sys
import traceback

import bpy

HERE = os.path.dirname(os.path.abspath(bpy.data.filepath or __file__))

RESULTS = []


def step(name):
    def deco(fn):
        def wrapper(*a, **k):
            print("\n=== %s ===" % name, flush=True)
            try:
                out = fn(*a, **k)
                RESULTS.append((name, True, out if isinstance(out, str) else "ok"))
                print("  PASS: %s" % (out if isinstance(out, str) else "ok"),
                      flush=True)
                return out
            except Exception as exc:                    # noqa: BLE001
                RESULTS.append((name, False, str(exc)))
                print("  FAIL: %s" % exc, flush=True)
                traceback.print_exc()
                return None
        return wrapper
    return deco


def parse_args():
    argv = sys.argv
    argv = argv[argv.index("--") + 1:] if "--" in argv else []
    args = {"project": "", "outdir": "", "zip": "", "engine": "EEVEE",
            "resolution": 900, "samples": 16}
    key = None
    for tok in argv:
        if tok.startswith("--"):
            key = tok[2:]
        elif key:
            args[key] = tok
            key = None
    return args


@step("install and enable add-on")
def install(zip_path):
    import addon_utils
    module = "bl_ext.user_default.quantum_chem_renderer"
    if zip_path and os.path.isfile(zip_path):
        bpy.ops.extensions.package_install_files(
            filepath=zip_path, repo="user_default", enable_on_install=True)
    else:
        raise RuntimeError("ZIP not found: %s" % zip_path)
    for candidate in (module, "quantum_chem_renderer"):
        try:
            addon_utils.enable(candidate, default_set=True, persistent=True)
            if candidate in [m.__name__ for m in addon_utils.modules()]:
                return candidate
        except Exception:
            continue
    enabled = [m.__name__ for m in addon_utils.modules()
               if "quantum_chem" in m.__name__]
    if not enabled:
        raise RuntimeError("add-on did not appear in the module list")
    return enabled[0]


@step("panels registered")
def check_panels():
    names = [c.bl_idname for c in bpy.types.Panel.__subclasses__()
             if getattr(c, "bl_idname", "").startswith("QCR_PT")]
    if not names:
        raise RuntimeError("no QCR panels registered")
    if not hasattr(bpy.types.Scene, "qcr"):
        raise RuntimeError("scene properties not registered")
    return "%d panels: %s" % (len(names), ", ".join(sorted(names)))


@step("scan project")
def scan(project):
    p = bpy.context.scene.qcr
    p.project_path = project
    bpy.ops.qcr.scan_project()
    if not p.scanned:
        raise RuntimeError("scan did not complete")
    return p.scan_summary


@step("build structure")
def build_structure():
    p = bpy.context.scene.qcr
    p.property_type = "STRUCTURE"
    p.structure.style = "BALL_STICK"
    bpy.ops.qcr.build(resolution="PREVIEW")
    objs = [o for o in bpy.data.objects if o.name.startswith("QCR_atom")]
    if not objs:
        raise RuntimeError("no atom objects created")
    tris = sum(len(o.data.polygons) for o in bpy.data.objects
               if o.type == "MESH" and o.name.startswith("QCR_"))
    return "%d atom object(s), %d polygons total" % (len(objs), tris)


@step("structure material styles")
def material_styles():
    """Every style must register, build and produce a distinct material."""
    import bpy as _b
    p = _b.context.scene.qcr
    p.property_type = "STRUCTURE"
    seen = {}
    for style in ("MATTE", "PLASTIC", "GLOSSY", "MIRROR", "GLASS"):
        p.structure.material_style = style
        _b.ops.qcr.build(resolution="PREVIEW")
        mats = [m for m in _b.data.materials
                if m.name.startswith("QCR_atom_") and style.lower() in m.name]
        if not mats:
            raise RuntimeError("no material created for style %s" % style)
        bsdf = next((n for n in mats[0].node_tree.nodes
                     if n.bl_idname == "ShaderNodeBsdfPrincipled"), None)
        if bsdf is None:
            raise RuntimeError("%s material has no Principled BSDF" % style)
        seen[style] = round(bsdf.inputs["Roughness"].default_value, 3)
    if len(set(seen.values())) < 3:
        raise RuntimeError("styles are not distinct: %s" % seen)
    return "roughness by style: %s" % seen


@step("colour management")
def colour_management():
    """Authored sRGB colours must reach Blender as linear values.

    A carbon of #1A1A1A is 0.102 in sRGB but 0.0103 linear.  Assigning the
    sRGB number straight to Base Color renders it as a mid grey (0.35 on
    screen) instead of near-black.
    """
    import bpy as _b
    p = _b.context.scene.qcr
    p.property_type = "STRUCTURE"
    p.structure.palette = "chemcraft"
    _b.ops.qcr.build(resolution="PREVIEW")
    mat = next((m for m in _b.data.materials
                if m.name.startswith("QCR_atom_C_chemcraft")), None)
    if mat is None:
        raise RuntimeError("no chemcraft carbon material")
    bsdf = next(n for n in mat.node_tree.nodes
                if n.bl_idname == "ShaderNodeBsdfPrincipled")
    v = float(bsdf.inputs["Base Color"].default_value[0])
    if not (0.005 < v < 0.02):
        raise RuntimeError(
            "carbon Base Color is %.4f; expected ~0.0103 (linear of sRGB "
            "0.102). A value near 0.102 means the sRGB->linear conversion is "
            "missing and carbon will render mid-grey." % v)
    return "chemcraft carbon Base Color = %.4f linear (sRGB 0.102)" % v


@step("ambient occlusion reaches the renderer")
def ambient_occlusion():
    """The AO control must actually change a renderer setting.

    Blender 5.0's EEVEE has no use_gtao; occlusion lives in Fast GI, and
    setting only the old name silently does nothing.
    """
    import bpy as _b
    p = _b.context.scene.qcr
    ee = _b.context.scene.eevee
    p.render.engine = "EEVEE"
    p.render.use_ao = False
    _b.ops.qcr.frame_camera()
    off = getattr(ee, "use_fast_gi", getattr(ee, "use_gtao", None))
    p.render.use_ao = True
    p.render.ao_distance = 0.8
    _b.ops.qcr.frame_camera()
    on = getattr(ee, "use_fast_gi", getattr(ee, "use_gtao", None))
    if on is None:
        return "skipped (no known AO property on this build)"
    if not (on and not off):
        raise RuntimeError("AO toggle had no effect (off=%s on=%s)" % (off, on))
    method = getattr(ee, "fast_gi_method", "n/a")
    return "off=%s on=%s method=%s" % (off, on, method)


@step("build isosurface")
def build_surface():
    p = bpy.context.scene.qcr
    caps = _capabilities()
    if caps.get("homo") in ("ready",):
        p.property_type = "ORBITAL"
        p.orbital_relative = "HOMO"
        p.orbital_offset = 0
        p.surface.isovalue = 0.03
        label = "HOMO"
    elif caps.get("density") == "ready":
        p.property_type = "DENSITY"
        p.surface.isovalue = 0.02
        label = "density"
    else:
        raise RuntimeError("no orbital or density cube available")
    p.surface.resolution = "PREVIEW"
    bpy.ops.qcr.build(resolution="PREVIEW")
    surfaces = [o for o in bpy.data.objects if o.name.startswith("QCR_surface")
                or o.name.startswith("QCR_orbital")
                or o.name.startswith("QCR_density")]
    if not surfaces:
        raise RuntimeError("no isosurface object created")
    tris = sum(len(o.data.polygons) for o in surfaces)
    return "%s: %d object(s), %d triangles" % (label, len(surfaces), tris)


@step("build ESP-mapped surface")
def build_esp():
    if _capabilities().get("esp") != "ready":
        return "skipped (no ESP + density cube pair)"
    p = bpy.context.scene.qcr
    p.property_type = "ESP"
    p.surface.resolution = "PREVIEW"
    bpy.ops.qcr.build(resolution="PREVIEW")
    obj = bpy.data.objects.get("QCR_esp_surface")
    if obj is None:
        raise RuntimeError("no ESP surface created")
    if "qcr_color" not in [a.name for a in obj.data.color_attributes]:
        raise RuntimeError("ESP surface has no colour attribute")
    return "%d triangles, colour attribute present" % len(obj.data.polygons)


@step("build QTAIM scene")
def build_qtaim():
    if _capabilities().get("qtaim") != "ready":
        return "skipped (no CPprop.txt)"
    p = bpy.context.scene.qcr
    p.property_type = "QTAIM"
    bpy.ops.qcr.build(resolution="PREVIEW")
    cps = [o for o in bpy.data.objects if o.name.startswith("QCR_cp_")]
    if not cps:
        raise RuntimeError("no critical-point objects created")
    return "%d critical-point object(s)" % len(cps)


@step("build spectrum")
def build_spectrum(outdir):
    if _capabilities().get("tddft_spectrum") != "ready":
        return "skipped (no TD-DFT output)"
    p = bpy.context.scene.qcr
    p.render.output_dir = outdir
    p.spectrum.export_csv = True
    p.spectrum.export_svg = True
    bpy.ops.qcr.build_spectrum()
    files = [f for f in os.listdir(outdir) if "UVVis" in f]
    if not files:
        raise RuntimeError("no spectrum files written")
    return ", ".join(sorted(files))


@step("render")
def render(outdir, engine, resolution, samples):
    p = bpy.context.scene.qcr
    p.render.engine = engine
    p.render.resolution_x = int(resolution)
    p.render.resolution_y = int(resolution)
    p.render.samples = int(samples)
    p.render.output_dir = outdir
    p.render.background = "WHITE"
    bpy.ops.qcr.frame_camera()
    bpy.ops.qcr.render()
    pngs = [f for f in os.listdir(outdir) if f.lower().endswith((".png", ".tif"))]
    if not pngs:
        raise RuntimeError("no image written")
    biggest = max(pngs, key=lambda f: os.path.getsize(os.path.join(outdir, f)))
    return "%s (%.0f kB)" % (biggest,
                             os.path.getsize(os.path.join(outdir, biggest)) / 1024)


@step("manifest")
def manifest(outdir):
    bpy.ops.qcr.save_manifest()
    import json
    from pathlib import Path
    found = list(Path(outdir).rglob("qcr_manifest.json"))
    prefs = bpy.context.preferences.addons.get(
        "bl_ext.user_default.quantum_chem_renderer")
    if prefs is not None:
        root = prefs.preferences.cache_root()
        found += list(Path(root).rglob("qcr_manifest.json"))
    if not found:
        raise RuntimeError("no manifest written")
    data = json.loads(found[0].read_text(encoding="utf-8"))
    return "%s: %d sources, %d commands, %d figures" % (
        found[0].name, len(data.get("sources", [])),
        len(data.get("commands", [])), len(data.get("figures", [])))


@step("save .blend")
def save_blend(outdir):
    path = os.path.join(outdir, "qcr_smoke_test.blend")
    bpy.ops.wm.save_as_mainfile(filepath=path)
    return path


def _capabilities():
    p = bpy.context.scene.qcr
    mod = sys.modules.get("bl_ext.user_default.quantum_chem_renderer.blender.state") \
        or sys.modules.get("quantum_chem_renderer.blender.state")
    if mod is None:
        return {}
    project = None
    for key, proj in mod.PROJECTS.items():
        project = proj
    if project is None:
        return {}
    return {c.id: c.status() for c in project.capability_list()}


def main():
    args = parse_args()
    outdir = args["outdir"] or os.path.join(HERE, "smoke_out")
    os.makedirs(outdir, exist_ok=True)
    zip_path = args["zip"] or os.path.join(
        HERE, "dist", "quantum_chem_renderer-1.0.0.zip")

    install(zip_path)
    check_panels()
    if args["project"]:
        scan(args["project"])
        build_structure()
        material_styles()
        colour_management()
        ambient_occlusion()
        build_surface()
        build_esp()
        build_qtaim()
        build_spectrum(outdir)
        render(outdir, args["engine"], args["resolution"], args["samples"])
        manifest(outdir)
        save_blend(outdir)
    else:
        print("no --project given; only registration was checked")

    print("\n" + "=" * 66)
    failed = [r for r in RESULTS if not r[1]]
    for name, ok, msg in RESULTS:
        print("  %-28s %s  %s" % (name, "PASS" if ok else "FAIL", msg[:60]))
    print("=" * 66)
    print("%d passed, %d failed" % (len(RESULTS) - len(failed), len(failed)))
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
