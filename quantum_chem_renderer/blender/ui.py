"""Sidebar panels.

Layout follows the workflow: Project -> External Tools -> Structure ->
Property -> Surface -> Colours & Legend -> Camera & Lighting -> Batch ->
Validation & Provenance.  Property-specific controls appear only for the
property that is selected, so the panel never shows an isovalue for a charge
plot.
"""

from __future__ import annotations

import os

import bpy
from bpy.types import Panel, UIList

from ..qcr import discovery, paths as qpaths
from . import state
from .prefs import get_prefs

CATEGORY = "QC Renderer"


class QCRPanel:
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = CATEGORY


def _project(context):
    p = context.scene.qcr
    if not p.project_path:
        return None
    return state.get_project(qpaths.normalize(bpy.path.abspath(p.project_path)))


def _capability(context, cid):
    project = _project(context)
    return project.capabilities.get(cid) if project else None


def _capability_row(layout, context, cid: str) -> bool:
    """Show availability for a capability; returns True when it is usable."""
    cap = _capability(context, cid)
    if cap is None:
        return True
    if cap.available and not cap.needs_generation:
        return True
    box = layout.box()
    if cap.available:
        box.label(text="Needs generating", icon="PLUS")
        for n in cap.notes:
            box.label(text=n)
    else:
        box.label(text="Not available", icon="ERROR")
        for m in cap.missing:
            _wrapped(box, m)
    return cap.available


def _wrapped(layout, text: str, width: int = 46) -> None:
    words = str(text).split()
    line = ""
    col = layout.column(align=True)
    col.scale_y = 0.75
    for w in words:
        if len(line) + len(w) + 1 > width:
            col.label(text=line)
            line = w
        else:
            line = (line + " " + w).strip()
    if line:
        col.label(text=line)


# ---------------------------------------------------------------------------
class QCR_PT_project(QCRPanel, Panel):
    bl_idname = "QCR_PT_project"
    bl_label = "Project"

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr

        col = layout.column(align=True)
        col.prop(p, "project_path", text="")
        row = col.row(align=True)
        row.prop(p, "recursive_scan", toggle=True)
        row.operator("qcr.scan_project", icon="VIEWZOOM")

        if p.job_running:
            box = layout.box()
            box.label(text=p.job_label or "Working...", icon="TIME")
            box.prop(p, "job_progress", text="")
            row = box.row()
            row.operator("qcr.cancel_job", icon="CANCEL")
            row.label(text="or press Esc")

        if p.scanned and p.scan_summary:
            box = layout.box()
            box.label(text=p.project_name, icon="FILE_FOLDER")
            _wrapped(box, p.scan_summary)
            row = box.row(align=True)
            row.operator("qcr.show_report", icon="INFO")
            op = row.operator("qcr.open_folder", text="", icon="FILE_FOLDER")
            op.target = "project"

            project = _project(context)
            if project is not None and project.jobs:
                box.prop(p, "active_job", text="Job")
                job = project.job(p.active_job)
                if job is not None and job.output is not None:
                    o = job.output
                    sub = box.column(align=True)
                    sub.scale_y = 0.8
                    sub.label(text=o.level_of_theory())
                    sub.label(text="charge %s   mult %s   %s electrons"
                              % (o.charge, o.multiplicity, o.n_electrons))
                    if o.homo_index() is not None:
                        sub.label(text="HOMO %d   LUMO %s   gap %s eV"
                                  % (o.homo_index(), o.lumo_index(),
                                     "%.3f" % o.gap_ev() if o.gap_ev() else "?"))
                    if o.ecp_atoms:
                        sub.label(text="ECP on: %s" % ", ".join(o.ecp_atoms[:4]),
                                  icon="INFO")
        elif p.project_path:
            layout.label(text="Not scanned yet.", icon="INFO")

        if p.last_error:
            box = layout.box()
            box.alert = True
            _wrapped(box, p.last_error)


class QCR_PT_tools(QCRPanel, Panel):
    bl_idname = "QCR_PT_tools"
    bl_label = "External Tools"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        layout = self.layout
        prefs = get_prefs(context)
        if prefs is None:
            layout.label(text="Preferences unavailable.", icon="ERROR")
            return
        rows = prefs.tool_status()
        ok_count = sum(1 for _, _, ok, _ in rows if ok)
        layout.label(text="%d of %d configured" % (ok_count, len(rows)),
                     icon="CHECKMARK" if ok_count else "ERROR")
        col = layout.column(align=True)
        col.scale_y = 0.85
        for name, path, ok, msg in rows:
            row = col.row()
            row.label(text=name, icon="CHECKMARK" if ok else "X")
            row.label(text=os.path.basename(path) if path else msg)
        row = layout.row(align=True)
        row.operator("qcr.detect_tools", icon="VIEWZOOM")
        row.operator("qcr.validate_tools", icon="CHECKMARK")
        layout.operator("preferences.addon_show",
                        text="Open Preferences", icon="PREFERENCES"
                        ).module = __package__.rsplit(".", 1)[0]


class QCR_PT_structure(QCRPanel, Panel):
    bl_idname = "QCR_PT_structure"
    bl_label = "Structure"

    def draw(self, context):
        layout = self.layout
        s = context.scene.qcr.structure
        layout.operator("qcr.style_preset", icon="PRESET")
        layout.prop(s, "style")
        layout.prop(s, "palette", text="Colours")
        row = layout.row(align=True)
        row.prop(s, "material_style", text="Material")
        col = layout.column(align=True)
        if s.material_roughness >= 0.0:
            col.prop(s, "material_roughness")
        else:
            col.prop(s, "material_roughness", text="Roughness (style default)")
        col.prop(s, "max_atom_brightness")
        col.prop(s, "atom_opacity")
        col = layout.column(align=True)
        if s.style == "SPACE_FILLING":
            col.prop(s, "atom_scale", text="vdW fraction")
        elif s.style == "LICORICE":
            col.prop(s, "licorice_radius")
        else:
            col.prop(s, "atom_scale")
            col.prop(s, "bond_radius")
            col.prop(s, "hydrogen_scale")
        row = layout.row(align=True)
        row.prop(s, "show_hydrogens", toggle=True)
        row.prop(s, "split_bond_colors", toggle=True)

        box = layout.box()
        box.prop(s, "show_labels", icon="FONT_DATA")
        if s.show_labels:
            col = box.column(align=True)
            col.prop(s, "label_mode", text="")
            col.prop(s, "label_placement", text="")
            col.prop(s, "atom_label_size")
            col.prop(s, "label_color_mode", text="")
            if s.label_color_mode == "FIXED":
                col.prop(s, "label_color", text="")
            col.prop(s, "hide_hydrogen_labels")
            col.prop(s, "label_elements")

        box = layout.box()
        box.label(text="Bonding", icon="LINKED")
        box.prop(s, "use_mayer")
        if s.use_mayer:
            box.prop(s, "mayer_threshold")
            _wrapped(box, "Connectivity from the ORCA Mayer analysis. This is "
                          "the only reliable way to judge metal-ligand bonds.")
        col = box.column(align=True)
        col.prop(s, "tolerance")
        col.prop(s, "metal_tolerance")
        col.prop(s, "hydrogen_tolerance")
        box.prop(s, "metal_needs_donor")
        box.prop(s, "max_metal_coordination")
        box.prop(s, "show_bond_orders")
        if s.show_bond_orders:
            r = box.row(align=True)
            r.prop(s, "double_bond_offset")
            r.prop(s, "dash_coordination", toggle=True)
        box.prop(s, "bond_edits", text="Edits")

        box = layout.box()
        box.label(text="Orientation", icon="ORIENTATION_GIMBAL")
        box.prop(s, "orientation", text="")
        if s.orientation == "PRINCIPAL":
            box.prop(s, "mass_weighted")
        box.operator("qcr.lock_orientation", icon="LOCKED")


class QCR_PT_property(QCRPanel, Panel):
    bl_idname = "QCR_PT_property"
    bl_label = "Property"

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr
        layout.prop(p, "property_type", text="")
        t = p.property_type

        if t == "ORBITAL":
            self._orbital(layout, context, p)
        elif t in ("DENSITY", "SPIN_DENSITY"):
            cid = "density" if t == "DENSITY" else "spin_density"
            if not _capability_row(layout, context, cid):
                pass
            elif _capability(context, cid) and \
                    _capability(context, cid).needs_generation:
                layout.operator("qcr.generate", icon="FILE_REFRESH").kind = "CUBE"
        elif t == "ESP":
            _capability_row(layout, context, "esp")
            self._esp(layout, p)
        elif t == "CHARGES":
            _capability_row(layout, context, "charges")
            self._charges(layout, p)
        elif t == "FUKUI":
            self._fukui(layout, context, p)
        elif t == "EXCITED":
            _capability_row(layout, context, "tddft_densities")
            self._excited(layout, p)
        elif t == "SPECTRUM":
            _capability_row(layout, context, "tddft_spectrum")
            self._spectrum(layout, p)
        elif t == "QTAIM":
            self._qtaim(layout, context, p)
        elif t == "NCI":
            self._nci(layout, context, p)

        layout.separator()
        col = layout.column(align=True)
        row = col.row(align=True)
        row.enabled = not p.job_running
        op = row.operator("qcr.build", text="Preview", icon="SHADING_TEXTURE")
        op.resolution = "PREVIEW"
        op = row.operator("qcr.build", text="Full", icon="SHADING_RENDERED")
        op.resolution = "FULL"
        col.operator("qcr.clear_scene", icon="TRASH")

    # -- per property -----------------------------------------------------
    def _orbital(self, layout, context, p):
        box = layout.box()
        row = box.row(align=True)
        for label in ("HOMO-1", "HOMO", "LUMO", "LUMO+1"):
            row.operator("qcr.set_orbital", text=label).which = label
        box.prop(p, "orbital_relative", text="")
        if p.orbital_relative == "ABSOLUTE":
            box.prop(p, "orbital_index")
        else:
            box.prop(p, "orbital_offset")
        project = _project(context)
        job = project.job(p.active_job) if project else None
        if job is not None and job.output is not None:
            o = job.output
            if o.unrestricted:
                box.prop(p, "orbital_spin", expand=True)
            try:
                from .builder import resolve_orbital_index, orbital_caption
                idx, _op, _name = resolve_orbital_index(p, job)
                box.label(text=orbital_caption(job, idx, p.orbital_spin),
                          icon="DOT")
            except Exception:
                pass
        box.prop(p, "use_manual_cube")
        if p.use_manual_cube:
            box.prop(p, "manual_cube", text="")

    def _esp(self, layout, p):
        s = p.esp
        box = layout.box()
        box.prop(s, "density_isovalue")
        _wrapped(box, "The surface is the electron-density isosurface; the "
                      "colour is the ESP sampled on it.")
        box.prop(s, "unit")
        row = box.row(align=True)
        row.prop(s, "auto_range", toggle=True)
        row.prop(s, "lock_range", toggle=True)
        sub = box.column(align=True)
        sub.enabled = not s.auto_range or s.lock_range
        sub.prop(s, "vmin")
        sub.prop(s, "vmax")
        box.prop(s, "symmetric")
        box.prop(s, "show_extrema")

    def _charges(self, layout, p):
        s = p.charges
        box = layout.box()
        box.prop(s, "scheme", text="")
        _wrapped(box, "Charges from different schemes are not comparable. "
                      "The scheme is written into the legend and the manifest.")
        box.prop(s, "difference_mode")
        if s.difference_mode:
            box.prop(s, "difference_job", text="minus")
        row = box.row(align=True)
        row.prop(s, "auto_range", toggle=True)
        row.prop(s, "lock_range", toggle=True)
        sub = box.column(align=True)
        sub.enabled = not s.auto_range
        sub.prop(s, "vmin")
        sub.prop(s, "vmax")
        box.prop(s, "show_labels")
        if s.show_labels:
            c = box.column(align=True)
            c.prop(s, "label_format")
            c.prop(s, "label_filter")
            c.prop(s, "label_threshold")
            c.prop(s, "label_size")
        box.operator("qcr.export_table", icon="EXPORT").kind = "CHARGES"

    def _fukui(self, layout, context, p):
        s = p.fukui
        box = layout.box()
        box.prop(s, "mode", expand=True)
        box.prop(s, "kind", text="")
        cid = "fukui_condensed" if s.mode == "CONDENSED" else "fukui_volumetric"
        _capability_row(box, context, cid)
        col = box.column(align=True)
        col.label(text="Species assignment:")
        col.prop(s, "job_n")
        col.prop(s, "job_np1")
        col.prop(s, "job_nm1")
        box.prop(s, "strict_validation")
        if s.mode == "VOLUMETRIC":
            box.prop(s, "isovalue")
        else:
            row = box.row(align=True)
            row.prop(s, "auto_range", toggle=True)
            row.prop(s, "lock_range", toggle=True)
            sub = box.column(align=True)
            sub.enabled = not s.auto_range
            sub.prop(s, "vmin")
            sub.prop(s, "vmax")
            box.prop(s, "show_labels")
            box.prop(s, "top_sites")
        box.operator("qcr.export_table", icon="EXPORT").kind = "FUKUI"

    def _excited(self, layout, p):
        s = p.excited
        box = layout.box()
        box.prop(s, "state", text="")
        box.prop(s, "kind", text="")
        box.prop(s, "isovalue")
        if s.kind == "NTO":
            box.prop(s, "n_pairs")
            box.prop(s, "show_weights")

    def _spectrum(self, layout, p):
        s = p.spectrum
        box = layout.box()
        box.prop(s, "source", text="")
        box.prop(s, "job", text="Job")
        row = box.row(align=True)
        row.prop(s, "axis", text="")
        row.prop(s, "shape", text="")
        row = box.row(align=True)
        row.prop(s, "fwhm")
        row.prop(s, "fwhm_unit", text="")
        box.prop(s, "auto_range")
        if not s.auto_range:
            r = box.row(align=True)
            r.prop(s, "x_min")
            r.prop(s, "x_max")
        box.prop(s, "energy_shift")
        row = box.row(align=True)
        row.prop(s, "show_sticks", toggle=True)
        row.prop(s, "normalize", toggle=True)
        row.prop(s, "fill_curve", toggle=True)
        col = box.column(align=True)
        col.prop(s, "width_mm")
        col.prop(s, "height_mm")
        col.prop(s, "font_pt")
        row = box.row(align=True)
        row.prop(s, "export_csv", toggle=True)
        row.prop(s, "export_svg", toggle=True)
        box.prop(s, "lock_axes")

    def _qtaim(self, layout, context, p):
        s = p.qtaim
        cap = _capability(context, "qtaim")
        box = layout.box()
        if cap is not None and cap.needs_generation:
            _capability_row(box, context, "qtaim")
            box.operator("qcr.generate", text="Run Multiwfn Topology",
                         icon="PLAY").kind = "QTAIM"
        elif cap is not None and not cap.available:
            _capability_row(box, context, "qtaim")
            return
        grid = box.grid_flow(columns=2, align=True)
        grid.prop(s, "show_ncp", toggle=True)
        grid.prop(s, "show_bcp", toggle=True)
        grid.prop(s, "show_rcp", toggle=True)
        grid.prop(s, "show_ccp", toggle=True)
        box.prop(s, "show_paths")
        if s.show_paths:
            box.prop(s, "allow_path_proxy")
            _wrapped(box, "Without a traced-path export from Multiwfn, curves "
                          "through each BCP are drawn and labelled as proxies.")
        col = box.column(align=True)
        col.prop(s, "cp_radius")
        col.prop(s, "path_radius")
        box.prop(s, "thin_structure")
        box.prop(s, "metal_only")
        box.prop(s, "color_by_property")
        if s.color_by_property:
            box.prop(s, "property_name", text="")
            box.prop(s, "colormap", text="")
        box.prop(s, "label_bcps")
        box.operator("qcr.export_table", icon="EXPORT").kind = "QTAIM"

    def _nci(self, layout, context, p):
        s = p.nci
        cap = _capability(context, "nci")
        box = layout.box()
        if cap is not None and cap.needs_generation:
            _capability_row(box, context, "nci")
            box.operator("qcr.generate", text="Run Multiwfn NCI",
                         icon="PLAY").kind = "NCI"
        elif cap is not None and not cap.available:
            _capability_row(box, context, "nci")
            return
        box.prop(s, "rdg_isovalue")
        box.prop(s, "density_cutoff")
        _wrapped(box, "Above the density cutoff the RDG surface is the covalent "
                      "region, not a non-covalent interaction; it is suppressed.")
        row = box.row(align=True)
        row.prop(s, "vmin")
        row.prop(s, "vmax")
        box.prop(s, "lock_range")
        box.prop(s, "opacity")
        box.operator("qcr.export_nci_scatter", icon="EXPORT")


class QCR_PT_surface(QCRPanel, Panel):
    bl_idname = "QCR_PT_surface"
    bl_label = "Surface"

    @classmethod
    def poll(cls, context):
        return context.scene.qcr.property_type in {
            "ORBITAL", "DENSITY", "SPIN_DENSITY", "ESP", "FUKUI", "EXCITED",
            "NCI"}

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr
        s = p.surface
        signed = p.property_type in {"ORBITAL", "SPIN_DENSITY", "FUKUI",
                                     "EXCITED"}

        if p.property_type not in {"ESP", "NCI", "FUKUI"}:
            box = layout.box()
            box.prop(s, "auto_isovalue")
            if s.auto_isovalue:
                box.prop(s, "auto_fraction")
            else:
                box.prop(s, "isovalue")
                if signed:
                    box.prop(s, "link_phases")
                    sub = box.row()
                    sub.enabled = not s.link_phases
                    sub.prop(s, "isovalue_negative")

        if signed:
            row = layout.row(align=True)
            row.prop(s, "show_positive", toggle=True)
            row.prop(s, "show_negative", toggle=True)
            layout.prop(s, "phase_preset")

        layout.prop(s, "material")
        row = layout.row(align=True)
        row.prop(s, "opacity_positive", text="Opacity +")
        if signed:
            row.prop(s, "opacity_negative", text="−")

        box = layout.box()
        box.label(text="Mesh", icon="MESH_DATA")
        box.prop(s, "resolution", expand=True)
        box.prop(s, "crop_margin")
        box.prop(s, "shade_smooth")
        box.prop(s, "smoothing")
        if s.smoothing:
            _wrapped(box, "Smoothing moves vertices away from the true "
                          "isosurface. It is recorded in the manifest.")
        row = box.row(align=True)
        row.prop(s, "prune_specks", toggle=True)
        if s.prune_specks:
            row.prop(s, "min_component_faces", text="")


class QCR_PT_colors(QCRPanel, Panel):
    bl_idname = "QCR_PT_colors"
    bl_label = "Colours and Legend"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr
        t = p.property_type
        if t == "ESP":
            layout.prop(p.esp, "colormap", text="")
            layout.prop(p.esp, "show_colorbar")
        elif t == "CHARGES":
            layout.prop(p.charges, "colormap", text="")
        elif t == "FUKUI":
            layout.prop(p.fukui, "colormap", text="")
        elif t == "NCI":
            layout.prop(p.nci, "colormap", text="")
            layout.prop(p.nci, "show_colorbar")
        elif t == "QTAIM":
            col = layout.column(align=True)
            col.prop(p.qtaim, "color_bcp")
            col.prop(p.qtaim, "color_rcp")
            col.prop(p.qtaim, "color_ccp")
            col.prop(p.qtaim, "color_ncp")
            col.prop(p.qtaim, "color_path")
        else:
            layout.prop(p.surface, "phase_preset")

        from ..qcr import colormaps
        name = {"ESP": p.esp.colormap, "CHARGES": p.charges.colormap,
                "FUKUI": p.fukui.colormap, "NCI": p.nci.colormap}.get(t)
        if name:
            cm = colormaps.get(name)
            box = layout.box()
            _wrapped(box, cm.description)
            if not cm.colorblind_safe:
                box.label(text="Not colourblind-safe", icon="ERROR")
        layout.separator()
        row = layout.row(align=True)
        row.prop(p.render, "show_legend", toggle=True)
        sub = row.row(align=True)
        sub.enabled = p.render.show_legend
        sub.prop(p.render, "show_phase_legend", toggle=True)
        col = layout.column(align=True)
        col.prop(p.render, "title")
        if p.render.title:
            col.prop(p.render, "title_size")
        col.prop(p.render, "panel_label")


class QCR_PT_camera(QCRPanel, Panel):
    bl_idname = "QCR_PT_camera"
    bl_label = "Camera and Lighting"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        layout = self.layout
        r = context.scene.qcr.render
        col = layout.column(align=True)
        col.prop(r, "camera_type", expand=True)
        col.prop(r, "camera_view", text="")
        col.prop(r, "camera_margin")
        row = layout.row(align=True)
        row.operator("qcr.frame_camera", icon="CAMERA_DATA")
        row.operator("qcr.camera_preset", text="", icon="FILE_TICK"
                     ).action = "SAVE"
        row.operator("qcr.camera_preset", text="", icon="RECOVER_LAST"
                     ).action = "APPLY"

        box = layout.box()
        box.label(text="Lighting", icon="LIGHT")
        box.prop(r, "lighting", text="")
        box.prop(r, "light_energy")
        box.prop(r, "light_contrast")
        col = box.column(align=True)
        col.prop(r, "key_azimuth")
        col.prop(r, "key_elevation")
        row = box.row(align=True)
        row.prop(r, "use_shadows", toggle=True)
        row.prop(r, "use_ao", toggle=True)
        if r.use_ao:
            box.prop(r, "ao_distance")

        box = layout.box()
        box.label(text="Output", icon="OUTPUT")
        box.prop(r, "engine", expand=True)
        box.prop(r, "samples")
        row = box.row(align=True)
        row.prop(r, "resolution_x", text="W")
        row.prop(r, "resolution_y", text="H")
        box.prop(r, "dpi")
        box.label(text="%.1f × %.1f mm at %d dpi"
                  % (r.resolution_x / r.dpi * 25.4,
                     r.resolution_y / r.dpi * 25.4, r.dpi))
        box.prop(r, "background", text="")
        if r.background == "CUSTOM":
            box.prop(r, "background_color", text="")
        row = box.row(align=True)
        row.prop(r, "file_format", text="")
        row.prop(r, "color_depth", text="")
        box.prop(r, "view_transform", text="")
        if r.view_transform != "STANDARD":
            _wrapped(box, "Non-standard view transforms alter mapped colours; "
                          "ESP and NCI colour bars will no longer match.")
        box.prop(r, "outline")
        if r.outline:
            box.prop(r, "outline_thickness")

        layout.prop(r, "output_dir")
        layout.prop(r, "filename_template")
        row = layout.row(align=True)
        row.prop(r, "overwrite", toggle=True)
        row.prop(r, "isolate_figure", toggle=True)
        layout.operator("qcr.render", icon="RENDER_STILL")


class QCR_UL_batch(UIList):
    def draw_item(self, context, layout, data, item, icon, active_data,
                  active_propname, index):
        row = layout.row(align=True)
        row.prop(item, "enabled", text="")
        row.label(text=item.name or os.path.basename(item.path))
        if item.status:
            icon_id = {"done": "CHECKMARK", "working": "TIME",
                       "queued": "DOT"}.get(item.status, "ERROR")
            row.label(text="", icon=icon_id)


class QCR_PT_batch(QCRPanel, Panel):
    bl_idname = "QCR_PT_batch"
    bl_label = "Batch Render"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr
        b = p.batch
        row = layout.row()
        row.template_list("QCR_UL_batch", "", b, "items", b, "active_index",
                          rows=4)
        col = row.column(align=True)
        col.operator("qcr.batch_add", text="", icon="ADD")
        col.operator("qcr.batch_remove", text="", icon="REMOVE")
        col.separator()
        col.operator("qcr.batch_clear", text="", icon="TRASH")
        layout.operator("qcr.batch_add_siblings", icon="FILE_FOLDER")

        box = layout.box()
        box.label(text="Keep identical across the series:")
        col = box.column(align=True)
        col.prop(b, "lock_isovalue")
        col.prop(b, "lock_color_range")
        col.prop(b, "lock_orientation")
        col.prop(b, "lock_camera")
        _wrapped(box, "Locking is what makes a series comparable: the same "
                      "isovalue and colour range in every panel.")
        layout.prop(b, "render_after_build")
        layout.prop(b, "keep_scenes")
        row = layout.row()
        row.enabled = not p.job_running and len(b.items) > 0
        row.operator("qcr.batch_run", icon="RENDER_ANIMATION")
        if b.items:
            statuses = [it.status for it in b.items if it.enabled]
            done = sum(1 for s in statuses if s == "done")
            failed = sum(1 for s in statuses if s.startswith("failed"))
            if done or failed:
                layout.label(text="%d done, %d failed" % (done, failed))
            for it in b.items:
                if it.status.startswith("failed"):
                    bx = layout.box()
                    bx.alert = True
                    _wrapped(bx, "%s: %s" % (it.name, it.status))


class QCR_PT_validation(QCRPanel, Panel):
    bl_idname = "QCR_PT_validation"
    bl_label = "Validation and Provenance"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        layout = self.layout
        p = context.scene.qcr
        prefs = get_prefs(context)

        project = _project(context)
        if project is not None:
            box = layout.box()
            box.label(text="Missing inputs", icon="INFO")
            unavailable = [c for c in project.capability_list()
                           if not c.available]
            if not unavailable:
                box.label(text="Everything is available.", icon="CHECKMARK")
            for c in unavailable:
                sub = box.column(align=True)
                sub.scale_y = 0.8
                sub.label(text=c.label, icon="X")
                for m in c.missing:
                    _wrapped(sub, "  " + m)

        if prefs is not None:
            cache = state.get_cache(prefs.cache_root(), p.project_name or "project")
            box = layout.box()
            summary = cache.summary()
            box.label(text="Cache: %d entries, %s"
                      % (summary["entries"], summary["total_size_human"]),
                      icon="FILE_CACHE")
            if summary["stale"]:
                box.label(text="%d stale" % summary["stale"], icon="ERROR")
            row = box.row(align=True)
            row.operator("qcr.cache_purge_stale", icon="TRASH")
            row.operator("qcr.cache_clear", icon="X")
            row = box.row(align=True)
            row.operator("qcr.save_manifest", icon="TEXT")
            row.operator("qcr.open_folder", text="", icon="FILE_FOLDER"
                         ).target = "cache"

        box = layout.box()
        box.prop(p, "show_diagnostics", text="Log", toggle=True,
                 icon="CONSOLE")
        if p.show_diagnostics:
            lines = state.log_lines(24)
            col = box.column(align=True)
            col.scale_y = 0.72
            if not lines:
                col.label(text="(empty)")
            for level, msg in lines:
                icon = {"ERROR": "ERROR", "WARNING": "ERROR"}.get(level, "DOT")
                for chunk in msg.splitlines()[:2]:
                    col.label(text=chunk[:70], icon=icon)
                    icon = "BLANK1"


CLASSES = (QCR_PT_project, QCR_PT_tools, QCR_PT_structure, QCR_PT_property,
           QCR_PT_surface, QCR_PT_colors, QCR_PT_camera, QCR_UL_batch,
           QCR_PT_batch, QCR_PT_validation)
