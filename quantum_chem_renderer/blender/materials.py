"""Material creation.

Materials are built with node groups that behave identically in EEVEE and
Cycles as far as base colour is concerned, so a preview render and a final
render show the same colours.  Colour-mapped surfaces read a per-vertex colour
attribute, which keeps the numeric value attached to the geometry rather than
baked into a texture.

Every material this module creates is prefixed ``QCR_`` and is reused by name,
so rebuilding a scene does not leak hundreds of duplicates.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

import bpy

PREFIX = "QCR_"
COLOR_ATTRIBUTE = "qcr_color"
VALUE_ATTRIBUTE = "qcr_value"


def srgb_to_linear(c: float) -> float:
    """Convert one sRGB-encoded channel to Blender's linear working space.

    Every colour in this add-on is authored as an sRGB hex value -- the Jmol
    palette, the colour maps, the phase pairs.  Blender's ``Base Color`` and
    ``FLOAT_COLOR`` attributes are **linear**, so assigning the sRGB number
    directly makes everything render lighter than it was authored: a carbon of
    #1A1A1A (0.102) comes out at 0.352 on screen, a mid grey rather than the
    near-black it should be.

    Converting here keeps one rule: values are sRGB everywhere in the add-on
    (and in the SVG exports, where sRGB is correct), and are converted once, at
    the boundary where they enter Blender.
    """
    c = max(0.0, min(1.0, float(c)))
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def linear_rgba(color: Sequence[float], alpha: float = 1.0
                ) -> Tuple[float, float, float, float]:
    return (srgb_to_linear(color[0]), srgb_to_linear(color[1]),
            srgb_to_linear(color[2]), float(alpha))


def _clear(mat: bpy.types.Material) -> Tuple[bpy.types.NodeTree, bpy.types.Node]:
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    out.location = (400, 0)
    return nt, out


def _principled(nt: bpy.types.NodeTree, location=(0, 0)):
    n = nt.nodes.new("ShaderNodeBsdfPrincipled")
    n.location = location
    return n


def _set(node, socket: str, value) -> bool:
    """Set a socket if this Blender version has it.  Socket names move between
    releases; a missing one must not abort material creation."""
    s = node.inputs.get(socket)
    if s is None:
        return False
    try:
        s.default_value = value
    except (TypeError, ValueError):
        return False
    return True


def get_or_create(name: str) -> Tuple[bpy.types.Material, bool]:
    full = name if name.startswith(PREFIX) else PREFIX + name
    mat = bpy.data.materials.get(full)
    if mat is not None:
        return mat, False
    return bpy.data.materials.new(full), True


def solid_material(name: str, color: Sequence[float], roughness: float = 0.45,
                   metallic: float = 0.0, alpha: float = 1.0,
                   emission: float = 0.0,
                   rebuild: bool = True) -> bpy.types.Material:
    mat, created = get_or_create(name)
    if not created and not rebuild:
        return mat
    nt, out = _clear(mat)
    bsdf = _principled(nt)
    rgba = linear_rgba(color, alpha)
    _set(bsdf, "Base Color", rgba)
    _set(bsdf, "Roughness", roughness)
    _set(bsdf, "Metallic", metallic)
    _set(bsdf, "Alpha", alpha)
    if emission > 0:
        _set(bsdf, "Emission Color", rgba)
        _set(bsdf, "Emission Strength", emission)
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
    _apply_blend(mat, alpha)
    mat.diffuse_color = rgba
    return mat


#: Shading recipes for atoms and bonds.  Values are Principled BSDF inputs.
#:
#: ``GLOSSY`` is the look of Chemcraft/GaussView figures: a fairly smooth
#: surface plus a clear coat, which puts a small bright highlight and a darker
#: terminator on every sphere.  That shading is what makes a *white* hydrogen
#: read as a ball against a white page -- a matte white sphere on white paper
#: has almost no visible form.
STRUCTURE_MATERIALS: Dict[str, Dict[str, float]] = {
    "MATTE":    {"roughness": 0.90, "metallic": 0.0, "coat": 0.0,
                 "specular": 0.20, "transmission": 0.0, "ior": 1.45},
    "PLASTIC":  {"roughness": 0.40, "metallic": 0.0, "coat": 0.0,
                 "specular": 0.50, "transmission": 0.0, "ior": 1.45},
    "GLOSSY":   {"roughness": 0.22, "metallic": 0.0, "coat": 0.65,
                 "specular": 0.60, "transmission": 0.0, "ior": 1.50},
    "MIRROR":   {"roughness": 0.12, "metallic": 0.85, "coat": 0.0,
                 "specular": 0.70, "transmission": 0.0, "ior": 1.45},
    "GLASS":    {"roughness": 0.05, "metallic": 0.0, "coat": 0.0,
                 "specular": 0.50, "transmission": 0.90, "ior": 1.50},
}

STRUCTURE_MATERIAL_DESCRIPTIONS = {
    "MATTE": "Flat, no highlight. Schematic and print-safe.",
    "PLASTIC": "Mild highlight. A neutral default.",
    "GLOSSY": "Smooth with a clear coat -- a bright highlight and a darker "
              "edge on every atom. Matches Chemcraft/GaussView figures and "
              "makes white hydrogens read against a white background.",
    "MIRROR": "Metallic and reflective. Striking, but reflections can be read "
              "as structure that is not there.",
    "GLASS": "Refractive. Best in Cycles; in EEVEE it approximates.",
}


def structure_material(name: str, color: Sequence[float],
                       style: str = "PLASTIC", alpha: float = 1.0,
                       roughness: Optional[float] = None,
                       rebuild: bool = True) -> bpy.types.Material:
    """Atom/bond material in one of the structure shading styles."""
    mat, created = get_or_create(name)
    if not created and not rebuild:
        return mat
    recipe = dict(STRUCTURE_MATERIALS.get(style, STRUCTURE_MATERIALS["PLASTIC"]))
    if roughness is not None:
        recipe["roughness"] = float(roughness)
    if style == "GLASS":
        alpha = min(alpha, 0.85)

    nt, out = _clear(mat)
    bsdf = _principled(nt)
    rgba = linear_rgba(color, alpha)
    _set(bsdf, "Base Color", rgba)
    _set(bsdf, "Roughness", recipe["roughness"])
    _set(bsdf, "Metallic", recipe["metallic"])
    _set(bsdf, "Alpha", alpha)
    _set(bsdf, "IOR", recipe["ior"])
    _set(bsdf, "Specular IOR Level", recipe["specular"])
    if recipe["coat"] > 0:
        _set(bsdf, "Coat Weight", recipe["coat"])
        _set(bsdf, "Coat Roughness", 0.03)
    if recipe["transmission"] > 0:
        _set(bsdf, "Transmission Weight", recipe["transmission"])
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
    _apply_blend(mat, alpha)
    mat.diffuse_color = rgba
    return mat


def surface_material(name: str, color: Sequence[float], style: str = "SOLID",
                     alpha: float = 1.0, rebuild: bool = True
                     ) -> bpy.types.Material:
    """Isosurface material in one of the presentation styles."""
    mat, created = get_or_create(name)
    if not created and not rebuild:
        return mat
    nt, out = _clear(mat)
    rgba = linear_rgba(color, alpha)

    if style == "GLASS":
        bsdf = _principled(nt)
        _set(bsdf, "Base Color", rgba)
        _set(bsdf, "Roughness", 0.05)
        _set(bsdf, "Transmission Weight", 1.0)
        _set(bsdf, "IOR", 1.45)
        _set(bsdf, "Alpha", max(alpha, 0.35))
        nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
        _apply_blend(mat, 0.5)
    elif style == "TRANSLUCENT":
        bsdf = _principled(nt)
        _set(bsdf, "Base Color", rgba)
        _set(bsdf, "Roughness", 0.35)
        _set(bsdf, "Alpha", min(alpha, 0.55))
        nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
        _apply_blend(mat, 0.55)
    elif style == "MATTE":
        bsdf = nt.nodes.new("ShaderNodeBsdfDiffuse")
        bsdf.location = (0, 0)
        _set(bsdf, "Color", rgba)
        _set(bsdf, "Roughness", 0.9)
        nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
        _apply_blend(mat, alpha)
    else:
        bsdf = _principled(nt)
        _set(bsdf, "Base Color", rgba)
        _set(bsdf, "Roughness", 0.4)
        _set(bsdf, "Alpha", alpha)
        nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
        _apply_blend(mat, alpha)

    mat.diffuse_color = rgba
    if hasattr(mat, "use_backface_culling"):
        mat.use_backface_culling = False
    return mat


def vertex_color_material(name: str, style: str = "SOLID", alpha: float = 1.0,
                          attribute: str = COLOR_ATTRIBUTE,
                          rebuild: bool = True) -> bpy.types.Material:
    """Material driven by a per-vertex colour attribute.

    Used for ESP-mapped density surfaces, NCI surfaces and charge-coloured
    atoms, where the colour *is* the datum.
    """
    mat, created = get_or_create(name)
    if not created and not rebuild:
        return mat
    nt, out = _clear(mat)
    attr = nt.nodes.new("ShaderNodeAttribute")
    attr.location = (-350, 0)
    attr.attribute_name = attribute
    try:
        attr.attribute_type = "GEOMETRY"
    except (AttributeError, TypeError):
        pass

    if style == "MATTE":
        bsdf = nt.nodes.new("ShaderNodeBsdfDiffuse")
        bsdf.location = (0, 0)
        nt.links.new(attr.outputs["Color"], bsdf.inputs["Color"])
        _set(bsdf, "Roughness", 0.9)
    else:
        bsdf = _principled(nt)
        nt.links.new(attr.outputs["Color"], bsdf.inputs["Base Color"])
        _set(bsdf, "Roughness", 0.35 if style != "GLASS" else 0.05)
        _set(bsdf, "Alpha", alpha)
        if style == "GLASS":
            _set(bsdf, "Transmission Weight", 0.85)
            _set(bsdf, "IOR", 1.45)
    nt.links.new(bsdf.outputs[0], out.inputs["Surface"])
    _apply_blend(mat, alpha)
    return mat


def emission_material(name: str, color: Sequence[float], strength: float = 1.0,
                      rebuild: bool = True) -> bpy.types.Material:
    """Flat, unlit colour -- used for legends, colour bars and labels so their
    colours are exact and unaffected by lighting."""
    mat, created = get_or_create(name)
    if not created and not rebuild:
        return mat
    nt, out = _clear(mat)
    em = nt.nodes.new("ShaderNodeEmission")
    em.location = (0, 0)
    _set(em, "Color", linear_rgba(color))
    _set(em, "Strength", strength)
    nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    mat.diffuse_color = linear_rgba(color)
    return mat


def _apply_blend(mat: bpy.types.Material, alpha: float) -> None:
    """Configure transparency in a version-tolerant way.

    Blender 4.2 replaced ``blend_method``'s options and 5.0 changed the set
    again, so every assignment is guarded.
    """
    transparent = alpha < 0.999
    for attr, value in (("blend_method", "BLEND" if transparent else "OPAQUE"),
                        ("shadow_method", "HASHED" if transparent else "OPAQUE"),
                        ("use_transparent_shadow", True)):
        if not hasattr(mat, attr):
            continue
        try:
            setattr(mat, attr, value)
        except (TypeError, ValueError):
            pass
    if transparent and hasattr(mat, "surface_render_method"):
        try:
            mat.surface_render_method = "BLENDED"
        except (TypeError, ValueError):
            pass
    if hasattr(mat, "use_backface_culling"):
        mat.use_backface_culling = False


#: Luminance limits that keep an atom distinguishable from the page.
_LIGHT_BG_MAX_LUMA = 0.90
_DARK_BG_MIN_LUMA = 0.16


def adjust_for_background(color: Sequence[float], background: str,
                          max_luma: float = _LIGHT_BG_MAX_LUMA
                          ) -> Tuple[float, float, float]:
    """Keep element colours visible against the chosen background.

    The Jmol palette makes hydrogen pure white and carbon in some schemes
    near-black.  On a white page a pure-white sphere disappears completely
    except for its shaded rim -- a whole t-Bu group can look like broken
    geometry.  This nudges only the extremes, so the palette a reader
    recognises is preserved.
    """
    r, g, b = (float(color[0]), float(color[1]), float(color[2]))
    luma = 0.2126 * r + 0.7152 * g + 0.0722 * b
    if background in {"WHITE", "TRANSPARENT", "CUSTOM"}:
        if luma > max_luma:
            f = max_luma / max(luma, 1e-6)
            return (r * f, g * f, b * f)
    elif background == "DARK":
        if luma < _DARK_BG_MIN_LUMA:
            lift = _DARK_BG_MIN_LUMA - luma
            return (min(1.0, r + lift), min(1.0, g + lift), min(1.0, b + lift))
    return (r, g, b)


def element_material(symbol: str, color: Sequence[float],
                     roughness: Optional[float] = None,
                     background: str = "WHITE",
                     palette: str = "jmol",
                     style: str = "PLASTIC",
                     alpha: float = 1.0,
                     max_luma: float = _LIGHT_BG_MAX_LUMA) -> bpy.types.Material:
    adjusted = adjust_for_background(color, background, max_luma)
    # Palette, style, roughness and opacity are all part of the name, so
    # changing any of them cannot silently reuse a material built for the
    # previous settings.
    name = "atom_%s_%s_%s_%s" % (symbol, palette, style.lower(),
                                 background.lower())
    if roughness is not None:
        name += "_r%02d" % int(round(roughness * 99))
    if alpha < 0.999:
        name += "_a%02d" % int(round(alpha * 99))
    name += "_l%02d" % int(round(max_luma * 99))
    return structure_material(name, adjusted, style=style, alpha=alpha,
                              roughness=roughness, rebuild=False)


def clear_qcr_materials() -> int:
    """Remove every material this add-on created that is no longer used."""
    n = 0
    for mat in list(bpy.data.materials):
        if mat.name.startswith(PREFIX) and mat.users == 0:
            bpy.data.materials.remove(mat)
            n += 1
    return n


def ensure_color_attribute(mesh: bpy.types.Mesh, name: str = COLOR_ATTRIBUTE):
    """Get or create a per-point FLOAT_COLOR attribute."""
    attr = mesh.color_attributes.get(name)
    if attr is None:
        attr = mesh.color_attributes.new(name=name, type="FLOAT_COLOR",
                                         domain="POINT")
    return attr


def _srgb_to_linear_array(a):
    import numpy as np
    a = np.clip(np.asarray(a, dtype=np.float32), 0.0, 1.0)
    return np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4)


def set_vertex_colors(mesh: bpy.types.Mesh, rgb, alpha: float = 1.0,
                      name: str = COLOR_ATTRIBUTE) -> None:
    """Write an (N, 3) or (N, 4) float array to a colour attribute."""
    import numpy as np
    rgb = np.asarray(rgb, dtype=np.float32)
    n = len(mesh.vertices)
    if rgb.shape[0] != n:
        raise ValueError("colour array has %d rows for %d vertices"
                         % (rgb.shape[0], n))
    # Colour attributes are linear, and every map in this add-on is authored in
    # sRGB, so convert here for the same reason as Base Color above.
    rgb = rgb.copy()
    rgb[:, :3] = _srgb_to_linear_array(rgb[:, :3])
    if rgb.shape[1] == 3:
        rgba = np.empty((n, 4), dtype=np.float32)
        rgba[:, :3] = rgb
        rgba[:, 3] = alpha
    else:
        rgba = rgb.astype(np.float32)
    attr = ensure_color_attribute(mesh, name)
    attr.data.foreach_set("color", rgba.ravel())
    mesh.update()


def set_value_attribute(mesh: bpy.types.Mesh, values,
                        name: str = VALUE_ATTRIBUTE) -> None:
    """Store the raw scalar behind the colours, so the geometry itself carries
    the number a reader could query."""
    import numpy as np
    values = np.asarray(values, dtype=np.float32).ravel()
    if values.shape[0] != len(mesh.vertices):
        return
    attr = mesh.attributes.get(name)
    if attr is None:
        attr = mesh.attributes.new(name=name, type="FLOAT", domain="POINT")
    attr.data.foreach_set("value", values)
