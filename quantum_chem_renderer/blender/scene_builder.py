"""Main-thread scene construction from prepared payloads."""

from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Sequence, Tuple

import bpy
import numpy as np

from ..qcr import colormaps, elements
from ..qcr import fukui as qfukui
from ..qcr import multiwfn_out as mw
from ..qcr import nci as qnci
from . import (build_qtaim, build_structure, build_surface, legend, materials,
               scene_setup, state)
from .builder import BuildError

MAIN_COLLECTION = "QCR Figure"


#: Fraction of the frame width reserved for a colour bar.
COLORBAR_RESERVE = 0.17


def wants_colorbar(props) -> bool:
    """Whether the current property draws a colour bar (so the camera has to
    leave room for it)."""
    if not props.render.show_legend:
        return False
    t = props.property_type
    if t == "ESP":
        return bool(props.esp.show_colorbar)
    if t == "NCI":
        return bool(props.nci.show_colorbar)
    if t == "CHARGES":
        return True
    if t == "FUKUI":
        return props.fukui.mode == "CONDENSED"
    return False


def clear_figure() -> None:
    for name in (build_structure.COLLECTION, build_surface.COLLECTION,
                 build_qtaim.COLLECTION, legend.COLLECTION):
        build_structure.clear_collection(name)


def _structure(payload, props, meta: Dict[str, Any],
               atom_colors: Optional[np.ndarray] = None,
               labels: Optional[Sequence[str]] = None,
               label_indices: Optional[Sequence[int]] = None) -> None:
    coll = build_structure.get_collection(build_structure.COLLECTION)
    meta["structure"] = build_structure.build(
        payload["molecule"], props.structure, coll,
        bonds=payload.get("bonds"), atom_colors=atom_colors,
        labels=labels, label_indices=label_indices, clear=True,
        background=props.render.background)
    meta["orientation"] = payload.get("orientation")


def _finalise(context, props, meta: Dict[str, Any], caption: str = "",
              legend_entries: Optional[Sequence[Dict[str, Any]]] = None,
              colorbar: Optional[Dict[str, Any]] = None) -> None:
    """Camera, lighting, world, then legends (which need the camera)."""
    r = props.render
    scene = context.scene
    # Widen the frame only when a colour bar is actually going to be drawn,
    # so figures without one stay tightly cropped.
    reserve = COLORBAR_RESERVE if (colorbar and r.show_legend) else 0.0
    meta["scene"] = scene_setup.apply_all(r, scene=scene, reserve_right=reserve)
    # Atom labels can only be lifted toward the viewer once the camera exists.
    meta["labels_placed"] = build_structure.place_labels_toward_camera(scene)
    legend.clear()
    if not r.show_legend:
        return
    text_color = legend.text_color_for_background(r.background)
    if r.title:
        # Leave room for the panel label, which sits further left.
        legend.title(r.title, scene=scene, size=r.title_size, color=text_color,
                     x=-0.35 if r.panel_label else -0.42)
        meta["title"] = r.title
    if colorbar:
        meta["colorbar"] = legend.color_bar(
            colorbar["cmap"], colorbar["vmin"], colorbar["vmax"],
            label=colorbar.get("label", ""), unit=colorbar.get("unit", ""),
            negative_text=colorbar.get("negative", ""),
            positive_text=colorbar.get("positive", ""),
            scene=scene, text_color=text_color)
    if legend_entries and r.show_phase_legend:
        # Drop the swatch list below the heading when one is present.
        top = 0.34 if r.title else 0.40
        meta["legend"] = legend.phase_legend(legend_entries, scene=scene,
                                             y=top, text_color=text_color)
    if caption:
        legend.caption(caption, scene=scene, color=text_color)
        meta["caption"] = caption
    if r.panel_label:
        legend.panel_label(r.panel_label, scene=scene, color=text_color)


# ---------------------------------------------------------------------------
# Builders
# ---------------------------------------------------------------------------
def build_structure_only(context, props, payload) -> Dict[str, Any]:
    meta: Dict[str, Any] = {"property": "STRUCTURE"}
    clear_figure()
    _structure(payload, props, meta)
    _finalise(context, props, meta, caption=payload.get("caption", ""))
    return meta


def build_scalar_field(context, props, payload) -> Dict[str, Any]:
    meta: Dict[str, Any] = {"property": props.property_type,
                            "cube": payload.get("cube_path"),
                            "field_stats": payload.get("stats")}
    clear_figure()
    _structure(payload, props, meta)
    coll = build_structure.get_collection(build_surface.COLLECTION)
    surf = props.surface
    # The total electron density is non-negative: extracting a "negative lobe"
    # would always be empty and a two-colour legend would be misleading.
    single_phase = payload.get("field_kind") == "density"
    saved_neg = surf.show_negative
    if single_phase:
        surf.show_negative = False
    try:
        objs, smeta = build_surface.build_phase_pair(
            payload["grid"], "QCR_%s" % props.property_type.lower(), surf,
            coll, crop_points=payload["molecule"].coords)
    finally:
        surf.show_negative = saved_neg
    meta["surface"] = smeta
    if not objs:
        raise BuildError(
            "No isosurface was produced.\n%s"
            % smeta.get("phases", {}).get("positive", {}).get(
                "reason", "Try a smaller isovalue."))

    preset = colormaps.PHASE_COLORS.get(surf.phase_preset,
                                        colormaps.PHASE_COLORS["classic"])
    entries = []
    if single_phase:
        entries.append({"label": "ρ(r) = %.4g e/bohr³" % smeta["isovalue_positive"],
                        "color": preset["positive"]})
    else:
        kind = "spin_density" if props.property_type == "SPIN_DENSITY" \
            else "orbital"
        conv = colormaps.convention(kind)
        if surf.show_positive:
            entries.append({
                "label": "%s  (+%.4g)" % (conv.get("positive", "positive"),
                                          smeta["isovalue_positive"]),
                "color": preset["positive"]})
        if surf.show_negative:
            entries.append({
                "label": "%s  (−%.4g)" % (conv.get("negative", "negative"),
                                          smeta["isovalue_negative"]),
                "color": preset["negative"]})

    caption = payload.get("caption") or ""
    lot = payload["molecule"].properties.get("level_of_theory", "")
    parts = [p for p in (caption, lot,
                         "isovalue %.4g a.u." % smeta["isovalue_positive"]) if p]
    _finalise(context, props, meta, caption="   |   ".join(parts),
              legend_entries=entries)
    return meta


def build_esp(context, props, payload) -> Dict[str, Any]:
    s = props.esp
    meta: Dict[str, Any] = {"property": "ESP",
                            "density_cube": payload["density_path"],
                            "esp_cube": payload["esp_path"],
                            "grid_check": payload["grid_check"]}
    if payload.get("resampling"):
        meta["resampling"] = payload["resampling"]
    clear_figure()
    _structure(payload, props, meta)

    esp_grid = payload["esp"]
    if s.auto_range and not s.lock_range:
        vmin, vmax = build_surface.resolve_range(
            _surface_esp_sample(payload), True, s.vmin, s.vmax,
            symmetric=s.symmetric, percentile=s.range_percentile)
    else:
        vmin, vmax = float(s.vmin), float(s.vmax)

    scale = {"AU": 1.0, "EV": 27.211386245988, "KCAL": 627.5094740631}[s.unit]
    unit_label = {"AU": "hartree/e (a.u.)", "EV": "eV",
                  "KCAL": "kcal mol⁻¹ e⁻¹"}[s.unit]

    coll = build_structure.get_collection(build_surface.COLLECTION)
    obj, smeta = build_surface.extract_mapped(
        payload["density"], s.density_isovalue, esp_grid, "QCR_esp_surface",
        props.surface, s.colormap, vmin, vmax, coll,
        opacity=props.surface.opacity_positive,
        crop_points=payload["molecule"].coords)
    meta["surface"] = smeta
    if obj is None:
        raise BuildError(smeta.get("reason", "No density isosurface produced."))

    conv = colormaps.convention("esp")
    _finalise(
        context, props, meta,
        caption="%s   |   density isovalue %.4g a.u.   |   ESP %s"
                % (payload["molecule"].properties.get("level_of_theory", ""),
                   s.density_isovalue, unit_label),
        colorbar={"cmap": s.colormap, "vmin": vmin * scale, "vmax": vmax * scale,
                  "label": "ESP", "unit": unit_label,
                  "negative": "− " + conv.get("negative_short", ""),
                  "positive": "+ " + conv.get("positive_short", "")}
        if s.show_colorbar else None)
    meta["esp_range"] = {"vmin": vmin, "vmax": vmax, "unit": s.unit,
                         "displayed_vmin": vmin * scale,
                         "displayed_vmax": vmax * scale,
                         "locked": bool(s.lock_range)}
    # Write the auto-chosen range back so the user can see it and lock it; a
    # locked range is left untouched, which is the point of locking.
    if not s.lock_range:
        s.vmin, s.vmax = float(vmin), float(vmax)
    return meta


def _surface_esp_sample(payload, max_samples: int = 200000) -> np.ndarray:
    """ESP values near the density isosurface, for choosing the colour range.

    Using the whole ESP grid would be dominated by nuclear-cusp values that
    never appear on the surface, giving a useless range.
    """
    dens = payload["density"]
    esp = payload["esp"]
    iso = 0.002
    mask = np.abs(dens.data - iso) < iso * 0.5
    idx = np.argwhere(mask)
    if idx.shape[0] == 0:
        return esp.data.ravel()
    if idx.shape[0] > max_samples:
        sel = np.random.default_rng(0).choice(idx.shape[0], max_samples,
                                              replace=False)
        idx = idx[sel]
    return esp.data[idx[:, 0], idx[:, 1], idx[:, 2]]


def build_charges(context, props, payload) -> Dict[str, Any]:
    s = props.charges
    values = payload["values"]
    meta: Dict[str, Any] = {"property": "CHARGES", "scheme": payload["scheme"],
                            "scheme_label": payload["scheme_label"],
                            "source": payload["source"],
                            "is_difference": payload["is_difference"]}
    clear_figure()
    if s.auto_range and not s.lock_range:
        vmin, vmax = build_surface.resolve_range(values, True, s.vmin, s.vmax,
                                                 symmetric=True, percentile=100.0)
        s.vmin, s.vmax = float(vmin), float(vmax)
    else:
        vmin, vmax = float(s.vmin), float(s.vmax)

    rgb = colormaps.map_values(values, vmin, vmax, s.colormap)
    mol = payload["molecule"]
    labels: List[str] = []
    label_idx: List[int] = []
    if s.show_labels:
        allowed = set(build_structure.parse_label_filter(s.label_filter, mol))
        for i in range(mol.natoms):
            if i not in allowed:
                continue
            if abs(float(values[i])) < s.label_threshold:
                continue
            if not props.structure.show_hydrogens and mol.numbers[i] == 1:
                continue
            try:
                labels.append(s.label_format % values[i])
            except (TypeError, ValueError):
                labels.append("%.2f" % values[i])
            label_idx.append(i)

    _structure(payload, props, meta, atom_colors=rgb,
               labels=labels or None, label_indices=label_idx or None)
    conv = colormaps.convention("charge")
    _finalise(
        context, props, meta,
        caption="%s charges   |   %s" % (payload["scheme_label"],
                                         mol.properties.get("level_of_theory", "")),
        colorbar={"cmap": s.colormap, "vmin": vmin, "vmax": vmax,
                  "label": payload["scheme_label"], "unit": "e",
                  "negative": "− " + conv.get("negative_short", "electron-rich"),
                  "positive": "+ " + conv.get("positive_short", "electron-poor")})
    meta["range"] = {"vmin": vmin, "vmax": vmax, "locked": bool(s.lock_range)}
    meta["values"] = [float(v) for v in values]
    return meta


def build_fukui(context, props, payload) -> Dict[str, Any]:
    s = props.fukui
    meta: Dict[str, Any] = {"property": "FUKUI", "kind": payload["kind"],
                            "mode": payload["mode"],
                            "convention": payload.get("convention", {}),
                            "validation": payload.get("validation", {})}
    clear_figure()
    conv = payload.get("convention", {})

    if payload["mode"] == "CONDENSED":
        values = payload["values"]
        if s.auto_range and not s.lock_range:
            vmin, vmax = build_surface.resolve_range(values, True, s.vmin, s.vmax,
                                                     symmetric=True,
                                                     percentile=100.0)
            s.vmin, s.vmax = float(vmin), float(vmax)
        else:
            vmin, vmax = float(s.vmin), float(s.vmax)
        rgb = colormaps.map_values(values, vmin, vmax, s.colormap)
        mol = payload["molecule"]
        labels, label_idx = [], []
        if s.show_labels:
            for i in range(mol.natoms):
                if not props.structure.show_hydrogens and mol.numbers[i] == 1:
                    continue
                labels.append("%.3f" % values[i])
                label_idx.append(i)
        if s.top_sites:
            ranked = qfukui.rank_sites(values, mol.symbols(), s.top_sites,
                                       largest=True)
            meta["top_sites"] = ranked
        _structure(payload, props, meta, atom_colors=rgb,
                   labels=labels or None, label_indices=label_idx or None)
        _finalise(
            context, props, meta,
            caption="%s   |   %s   |   %s"
                    % (qfukui.FUKUI_LABEL[payload["kind"]],
                       payload.get("scheme_label", ""),
                       mol.properties.get("level_of_theory", "")),
            colorbar={"cmap": s.colormap, "vmin": vmin, "vmax": vmax,
                      "label": qfukui.FUKUI_LABEL[payload["kind"]],
                      "unit": "e",
                      "negative": "− " + conv.get("negative_short", ""),
                      "positive": "+ " + conv.get("positive_short", "")})
        meta["range"] = {"vmin": vmin, "vmax": vmax}
        meta["values"] = [float(v) for v in values]
        meta["extra"] = payload.get("extra", {})
        return meta

    # volumetric
    _structure(payload, props, meta)
    coll = build_structure.get_collection(build_surface.COLLECTION)
    surf = props.surface
    old_iso = surf.isovalue
    surf.isovalue = float(s.isovalue)
    try:
        objs, smeta = build_surface.build_phase_pair(
            payload["grid"], "QCR_fukui_%s" % payload["kind"], surf, coll,
            crop_points=payload["molecule"].coords)
    finally:
        surf.isovalue = old_iso
    meta["surface"] = smeta
    meta["field"] = payload.get("meta", {})
    if not objs:
        raise BuildError("No isosurface at %g -- try a smaller isovalue."
                         % s.isovalue)
    preset = colormaps.PHASE_COLORS.get(surf.phase_preset,
                                        colormaps.PHASE_COLORS["classic"])
    entries = [{"label": "+ " + conv.get("positive", "positive"),
                "color": preset["positive"]},
               {"label": "− " + conv.get("negative", "negative"),
                "color": preset["negative"]}]
    _finalise(context, props, meta,
              caption="%s = %s   |   isovalue %.4g e/bohr³"
                      % (qfukui.FUKUI_LABEL[payload["kind"]],
                         payload.get("meta", {}).get("expression", ""),
                         s.isovalue),
              legend_entries=entries)
    return meta


def build_nci(context, props, payload) -> Dict[str, Any]:
    s = props.nci
    meta: Dict[str, Any] = {"property": "NCI",
                            "rdg_cube": payload["rdg_path"],
                            "signed_cube": payload["signed_path"],
                            "provenance": payload["provenance"]}
    clear_figure()
    _structure(payload, props, meta)

    data = qnci.NCIData(payload["rdg_grid"], payload["signed_grid"])
    masked = qnci.masked_rdg(data, s.density_cutoff)
    coll = build_structure.get_collection(build_surface.COLLECTION)
    obj, smeta = build_surface.extract_mapped(
        masked, s.rdg_isovalue, payload["signed_grid"], "QCR_nci_surface",
        props.surface, s.colormap, s.vmin, s.vmax, coll, opacity=s.opacity,
        crop_points=payload["molecule"].coords)
    meta["surface"] = smeta
    if obj is None:
        raise BuildError(
            smeta.get("reason", "No RDG isosurface produced.")
            + "\nTry a larger RDG isovalue or a larger density cutoff.")
    meta["volumes"] = qnci.volume_by_band(data, s.rdg_isovalue, s.density_cutoff)
    conv = colormaps.convention("nci")
    _finalise(
        context, props, meta,
        caption="RDG isosurface s = %.2f   |   |sign(λ₂)ρ| ≤ %.3f a.u."
                % (s.rdg_isovalue, s.density_cutoff),
        colorbar={"cmap": s.colormap, "vmin": s.vmin, "vmax": s.vmax,
                  "label": "sign(λ₂)ρ", "unit": "a.u.",
                  "negative": "attractive", "positive": "repulsive"}
        if s.show_colorbar else None)
    return meta


def build_qtaim_scene(context, props, payload) -> Dict[str, Any]:
    meta: Dict[str, Any] = {"property": "QTAIM", "source": payload["source"]}
    clear_figure()

    # Critical points sit exactly on the bond axis. Unless the bonds are drawn
    # thinner than the point radius, every BCP ends up hidden inside a cylinder
    # and the figure looks as though the analysis found nothing.
    st = props.structure
    saved = (st.bond_radius, st.licorice_radius, st.atom_scale, st.style)
    if props.qtaim.thin_structure:
        thin = float(props.qtaim.cp_radius) * 0.55
        st.bond_radius = min(st.bond_radius, thin)
        st.licorice_radius = min(st.licorice_radius, thin)
        if st.style == "SPACE_FILLING":
            st.style = "BALL_STICK"
        st.atom_scale = min(st.atom_scale, 0.22)
        meta["thin_structure"] = {"bond_radius": st.bond_radius,
                                  "atom_scale": st.atom_scale}
    try:
        _structure(payload, props, meta)
    finally:
        (st.bond_radius, st.licorice_radius, st.atom_scale, st.style) = saved
    coll = build_structure.get_collection(build_qtaim.COLLECTION)
    qmeta = build_qtaim.build(payload["cps"], props.qtaim, payload["molecule"],
                              coll, clear=True)
    meta["qtaim"] = qmeta
    entries = [{"label": e["label"] + ("  (%d)" % e["count"] if "count" in e
                                       else ""),
                "color": e["color"]} for e in qmeta.get("legend", [])]
    ph = payload["poincare_hopf"]
    caption = "QTAIM: %d BCP, %d RCP, %d CCP" % (
        qmeta["counts"][mw.CP_BOND], qmeta["counts"][mw.CP_RING],
        qmeta["counts"][mw.CP_CAGE])
    if not ph[1]:
        caption += "   |   Poincaré–Hopf sum %d (expected 1)" % ph[0]
    _finalise(context, props, meta, caption=caption, legend_entries=entries)
    return meta


def build_excited(context, props, payload) -> Dict[str, Any]:
    meta: Dict[str, Any] = {"property": "EXCITED", "kind": payload["kind"],
                            "cube": payload["cube_path"]}
    clear_figure()
    _structure(payload, props, meta)
    coll = build_structure.get_collection(build_surface.COLLECTION)
    surf = props.surface
    old = surf.isovalue
    surf.isovalue = float(props.excited.isovalue)
    try:
        objs, smeta = build_surface.build_phase_pair(
            payload["grid"], "QCR_excited", surf, coll,
            crop_points=payload["molecule"].coords)
    finally:
        surf.isovalue = old
    meta["surface"] = smeta
    if not objs:
        raise BuildError("No isosurface produced for the excited-state density.")
    conv = colormaps.convention("difference_density")
    preset = colormaps.PHASE_COLORS.get(surf.phase_preset,
                                        colormaps.PHASE_COLORS["classic"])
    entries = [{"label": conv.get("positive", "gained"), "color": preset["positive"]},
               {"label": conv.get("negative", "lost"), "color": preset["negative"]}]
    _finalise(context, props, meta,
              caption="%s   |   %s" % (payload["caption"], payload["kind"]),
              legend_entries=entries)
    return meta


BUILDERS = {
    "STRUCTURE": build_structure_only,
    "ORBITAL": build_scalar_field,
    "DENSITY": build_scalar_field,
    "SPIN_DENSITY": build_scalar_field,
    "ESP": build_esp,
    "CHARGES": build_charges,
    "FUKUI": build_fukui,
    "EXCITED": build_excited,
    "QTAIM": build_qtaim_scene,
    "NCI": build_nci,
}
