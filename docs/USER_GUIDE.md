# User guide

Panels appear in the 3D viewport sidebar (**N**) under the **QC Renderer**
tab, in workflow order: Project → External Tools → Structure → Property →
Surface → Colours and Legend → Camera and Lighting → Batch Render →
Validation and Provenance.

Property-specific controls appear only for the property that is selected.

---

## 1. Project

1. Choose your ORCA job folder. **Include subfolders** is on by default, so a
   layout like `01_structure / 02_orca / 03_multiwfn / RESULTS` is picked up in
   one go.
2. **Scan Project**. The folder is only read.
3. The summary line reports jobs, cube files, and how many visualisations are
   available. **Detected calculations** opens the full report.

### What the scan works out

* Files are grouped into **jobs** by basename, honouring compound suffixes
  (`.molden.input`, `.out.ABS.dat`, `.property.txt`, `.TDDFTGuess.gbw`).
* A group is a job only if it contains a real calculation file. `summary.csv`
  and `summary.json` are not a job; a wrapper `.log` that is not ORCA output is
  ignored.
* ORCA's per-element `<job>_atomNN` Hirshfeld helper jobs are tagged as
  fragments and never compete to be the reference.
* Roles **N**, **N+1**, **N−1** come from electron counts and charges in the
  outputs. Renaming a file does not change the assignment; a job whose name
  says `Np1` but whose output disagrees is reported as such.

### Job selector

Picking a job sets the geometry, orbital energies, charges and Mayer bond
orders used everywhere else. The panel shows its level of theory, charge,
multiplicity, electron count, HOMO/LUMO indices, gap and any ECP.

---

## 2. Structure

**Style presets.** The button at the top of the panel sets everything at once:

| Preset | What it does |
|---|---|
| **Chemcraft / GaussView** | Black carbon, large white hydrogens, element labels on the atoms, orange/green orbital phases, translucent surfaces, no phase swatches. The look of most published orbital figures. |
| **Jmol default** | Grey carbon, red/blue phases, solid surfaces, no labels |
| **Colourblind-safe** | Blue/orange phases and a colourblind-safe map for every coloured property |
| **Dark presentation** | Dark background, lightened palette, larger labels |

A preset only writes settings; everything stays editable afterwards.

**Styles**: ball-and-stick, licorice, space-filling, wireframe.

**Colours** chooses the element palette: *Jmol* (grey carbon, the web default),
*Chemcraft* (near-black carbon, saturated heteroatoms, warm metals) or
*Dark background* (lightened for slides). Only the elements that differ are
overridden, so anything unlisted keeps its familiar Jmol colour.

**Material** shades the atoms and bonds:

| Style | Look |
|---|---|
| **Matte** | flat, no highlight; schematic and print-safe |
| **Plastic** | mild highlight; a neutral default |
| **Glossy** | smooth with a clear coat -- a bright highlight and a darker edge on every atom. Matches Chemcraft/GaussView, and it is what makes a *white* hydrogen read against a white page |
| **Mirror** | metallic and reflective; striking, but reflections can be misread as structure |
| **Glass** | refractive; best in Cycles |

*Roughness* overrides the style's own value (-1 keeps the style default; lower
is glossier). *Max brightness* caps how light an atom may be drawn on a light
background -- pure-white hydrogen vanishes on white paper, so it is limited to
0.90 luminance by default; lower it for more edge. *Atom opacity* makes the
structure partly transparent so a surface around it stays readable.

Three things together make a white hydrogen read as a ball, and the Chemcraft
preset sets all of them: **Glossy** material, **Contrast** in the lighting
panel, and a thin **Outline**.

**Hydrogen size** scales hydrogen spheres alone. The covalent radius makes them
a dot next to carbon; about 1.4-1.5 gives the prominent white hydrogens of
published ball-and-stick figures.

**Atom labels** draws element symbols on the atoms:

* *Label* -- `C`, `C12` or `12`.
* *Placement* -- *On the atom* writes the symbol across the sphere facing the
  camera (the Chemcraft look); *Above the atom* offsets it clear of the sphere.
* *Label colour* -- *Auto contrast* picks black or white per atom, so a symbol
  is readable on both a white hydrogen and a black carbon.
* *Skip hydrogen labels* and *Label only* thin out crowded figures. *Label
  only* takes element symbols and/or 1-based indices, e.g. `Pd, S, O, 12`.

Labels are billboards: they always face the camera, and they are lifted toward
the viewer after the camera is framed so they are never buried in a sphere.

**Bonding.** Leave *Use Mayer bond orders* on when the output has a Mayer
analysis — it is the only reliable way to judge metal–ligand bonding. With it
on, `Bond-order threshold` (default 0.15) decides what counts as a bond.

Without Mayer data, distance rules apply, with separate tolerances for
main-group, metal and hydrogen contacts:

* **Metals bond to donors only** — prevents nonsensical M···C and M···H bonds
  invented purely from distance.
* **Max coordination** — caps a metal's bond count, keeping the strongest.

**Draw bond orders** renders doubles and triples as multiple cylinders and
coordination bonds as dashed tubes.

**Manual bonds** takes edits one per line or comma-separated, 1-based:

```
+12-14 double     add a double bond between atoms 12 and 14
-3-9              remove the bond between atoms 3 and 9
+1-4 coordination
```

**Orientation**

| Mode | Result |
|---|---|
| As calculated | original frame |
| Principal axes | longest axis → +X |
| Best-fit plane | the molecular plane faces the front camera (default) |
| Locked reference | reuse a stored orientation |

**Lock Current Orientation** stores the matrix so every compound in a series is
drawn from the same viewpoint.

---

## 3. Molecular orbitals

1. Property → **Molecular orbital**.
2. **HOMO-1 / HOMO / LUMO / LUMO+1** buttons, or choose *Absolute index* and
   type one, or an offset from HOMO/LUMO.
3. The panel shows what you selected: `MO 175 (occupied, -5.848 eV, occ 2.00)`.
4. For unrestricted references, pick **Alpha** or **Beta**.

If a matching cube exists it is used. Otherwise `orca_plot` generates one from
the `.gbw` and caches it. The generated cube's header is checked against the
request — a cube of the wrong orbital is rejected, not rendered.

In **Surface**: isovalue (default 0.03), linked ± values, per-phase visibility
and opacity, phase colour preset, material (solid / translucent / glass /
matte).

**Auto isovalue** picks the value enclosing a fixed fraction of |ψ| mass. Use
it to explore, then switch to a fixed value before making a series — a series
with per-molecule isovalues is not comparable, which is why the fixed value is
what gets written into the filename and the caption.

---

## 4. Electron and spin density

**Electron density** draws one surface (default isovalue 0.02); a negative lobe
of a non-negative quantity would always be empty.

**Spin density** draws a signed pair. It is only offered when an open-shell
job exists — for a closed-shell reference the spin density is identically zero,
and the panel says so rather than showing an empty figure.

---

## 5. MEP / ESP surface

Needs an electron-density cube **and** an ESP cube. With only an ESP cube the
panel explains that an ESP isosurface is a different quantity and refuses.

* **Density isovalue** — 0.002 a.u. is the standard molecular surface.
* **Units** — a.u., eV or kcal·mol⁻¹·e⁻¹; the colour bar follows.
* **Auto range** — a robust symmetric percentile of the ESP values *on the
  surface*, not of the whole grid.
* **Lock range** — freeze it so a series is comparable. This is the single most
  important switch for comparing compounds.
* **Symmetric range** — keeps white at V = 0.

The colour bar states the units and labels its ends `+ electron-poor` and
`− electron-rich`.

If the two cubes are on different grids the ESP is resampled onto the density
grid and the manifest records it.

---

## 6. Atomic charges

Pick a scheme; only schemes actually present in the output are offered.

* **Auto range** / **Lock range** — as for ESP.
* **Numeric labels** with a format string, a size, and two filters:
  *Label only* (`Pd, S, 12` — symbols and/or 1-based indices) and
  *Label threshold* (only label atoms above a magnitude).
* **Charge difference** — subtract another job's charges of the same scheme.
* **Export Table** — CSV with every scheme side by side.

The scheme appears in the colour-bar label, the caption and the manifest. The
add-on never puts two schemes on one scale.

---

## 7. Fukui functions and the dual descriptor

**Condensed (per atom)** — the usual choice. Reads Multiwfn's `CDFT.txt` if
present, otherwise computes from the charges of the three species.

**Volumetric (3-D)** — isosurfaces of f⁺, f⁻, f⁰ or Δf from three density
cubes; generated from the three `.gbw` files if the cubes are missing.

Assign the three species in the panel (auto-filled from the scan). Leave
**Strict validation** on: it refuses to subtract calculations that do not
describe the same system at N−1/N/N+1 — see
[CONVENTIONS.md §6](CONVENTIONS.md) for the full list of checks.

**Highlight top sites** ranks the most reactive atoms and stores the ranking in
the manifest.

---

## 8. TD-DFT spectra

Property → **UV/Vis spectrum**.

* **Source** — *ORCA output* (parsed transitions, broadened here) or
  *orca_mapspc* (ORCA's own broadening).
* **Axis** — nm, eV or cm⁻¹. Broadening always happens on a linear energy
  grid; the wavelength plot is that grid relabelled.
* **Line shape** — Gaussian or Lorentzian, both area-normalised to the same
  integrated intensity.
* **FWHM** in cm⁻¹ or eV. 3000 cm⁻¹ is a reasonable solution-phase default.
* **Energy shift** — a rigid shift, recorded in the CSV header and the
  manifest.
* **Lock axes** — identical axes across a series.

**Build Spectrum** writes a publication SVG (vector, sized in millimetres with
a real point size) plus a CSV of the curve and a second CSV of the stick list.

---

## 9. Excited-state densities

NTO hole/electron pairs, difference densities, attachment/detachment,
transition densities and natural difference orbitals, from ORCA-generated
cubes. Pick the state from a list showing energy, wavelength, oscillator
strength and the dominant orbital pair.

If no cube exists the panel names the `orca_plot` menu that produces it
(6 for CIS/TD-DFT difference densities, 7 for transition densities) and the
`.cis` file it needs. The add-on does not reconstruct these densities itself.

---

## 10. QTAIM

If `CPprop.txt` is present it is used directly. Otherwise **Run Multiwfn
Topology** produces one, via `orca_2aim` first if no `.wfn` exists.

Toggle each critical-point type independently. Nuclear points are off by
default because they sit inside the atoms.

* **Thin structure** (on) draws the molecule with thin bonds while showing
  topology. Without it, critical points sit *inside* the bond cylinders and the
  figure looks as though the analysis found nothing.
* **Bond paths** — traced paths when Multiwfn exported them; otherwise
  **path proxies**, curves through each BCP, clearly labelled as not traced.
* **Colour points by property** — ρ, ∇²ρ, ellipticity, H(r) or G(r).
* **Metal contacts only** — restricts to BCPs involving a metal.
* **Export Table** — CSV of every BCP with its atoms, distance, ρ, ∇²ρ,
  ellipticity, H(r) and interaction character.

The caption reports the counts and, when the Poincaré–Hopf relation fails, the
sum and what it should have been.

---

## 11. NCI / RDG

Uses RDG and sign(λ₂)ρ cubes from Multiwfn, NCIPLOT or Critic2, or generates
them with **Run Multiwfn NCI**.

* **RDG isovalue** — 0.5 is standard.
* **Density cutoff** — 0.05 a.u.; above it the surface is the covalent region,
  not an NCI feature, and is suppressed.
* **Colour range** — ±0.035 a.u., lockable for a series.
* **Export RDG Scatter** — the RDG vs sign(λ₂)ρ scatter as SVG, coloured with
  the same map as the 3-D surface so the two panels read together.

If the surfaces look sparse, the input grid is probably too coarse: Multiwfn's
"medium quality" grid is about 500k points. Re-run its NCI analysis at high
quality.

---

## 12. Camera, lighting and rendering

* **Orthographic** by default — no perspective distortion of bond lengths.
* **View** — front, top, right, isometric, or the current viewport.
* **Framing margin** — 1.15 is a tight publication crop.
* **Lighting** — neutral studio (three-point), flat, or studio plus rim.
* **Engine** — EEVEE is fast and fine for most figures; Cycles for glass
  surfaces and accurate ambient occlusion.
* **Background** — white, transparent, dark or custom.
* **View transform** — leave on **Standard**. Filmic and AgX change mapped
  colours, so an ESP or NCI colour bar would no longer match its surface.
* **DPI** — the panel shows the physical size, e.g. `203.2 × 152.4 mm at 300
  dpi`, and it is written to the `_render.json` sidecar.
* **Save / apply camera preset** — reuse an exact viewpoint.

**Render Figure** writes the image, the sidecar and a manifest entry.

---

## 13. Batch rendering a series

1. Build and tune one compound until the figure is right.
2. **Batch Render** → **Add Folder** for each compound, or **Add Sibling
   Folders** to pick up every calculation folder beside the current one.
3. Choose what stays identical: isovalue, colour range, orientation, camera.
4. **Run Batch**.

Each folder is scanned, the same property is built with the locked settings,
and a figure is rendered with a name encoding compound, property, state and
settings. Per-item status is shown, failures are listed with their reason, and
the batch continues past a failure rather than aborting.

Locking is what makes a series comparable: the same isovalue and the same
colour range in every panel. All locks are recorded in the manifest.

---

## 14. Long operations

Cube reads, external tools and surface extraction run on a **worker thread**;
Blender stays responsive. The Project panel shows a progress bar, and **Esc**
or **Cancel** stops the job at the next safe point. Blender data is only ever
created on the main thread.

In `--background` mode the same operators run synchronously, so scripts work
unchanged.

---

## 15. Validation and provenance

The last panel shows:

* **Missing inputs** — every unavailable visualisation and what it needs.
* **Cache** — entry count, size, stale count, with purge and clear.
* **Save Manifest** — write `qcr_manifest.json` now.
* **Log** — recent messages, errors first, in plain language.
