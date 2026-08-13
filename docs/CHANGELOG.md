# Changelog

All notable changes are recorded here. Versions follow semantic versioning.

## [1.3.0] — 2026-07-31

A colour-management fix that affects every rendered colour, and lighting that
follows the camera.

### Fixed
- **sRGB colours were assigned to Blender's linear inputs.** Element palettes,
  colour maps and phase pairs are all authored as sRGB hex, but material
  ``Base Color`` and ``FLOAT_COLOR`` vertex attributes are linear. Feeding the
  sRGB number straight in made everything render lighter than authored: a
  ``#1A1A1A`` carbon displayed at about ``#5A5A5A``, a mid grey. Conversion now
  happens once, at the boundary where a colour enters Blender. SVG exports keep
  sRGB, which is correct there, so nothing about the 2-D output changes.
- **The key light was behind the subject.** Light directions were fixed world
  vectors, and for the default front view the key ended up on the far side of
  the molecule, lighting the faces the camera cannot see and leaving the
  visible ones flat. Lighting is now placed **relative to the camera**, so the
  key is always on the viewer's side and a series keeps identical lighting when
  the view changes.

### Added
- **Key azimuth and elevation** controls, in degrees relative to the camera.
  The default (-30 deg, +35 deg) is an upper-left key.
- The Chemcraft preset now uses lighting angle rather than an outline to give
  pale atoms their form: **Outline is off**, key at (-32 deg, +38 deg).

### Verified
- Chemcraft carbon Base Color is 0.0103 linear (sRGB 0.102), and the rendered
  carbon region dropped from a mean of ~0.35 to 0.19 with its darkest decile at
  0.076 -- black, as authored.
- ESP colour bar and the surface it describes still agree, since both pass
  through the same conversion.
- New smoke-test step asserts the conversion, so a regression here cannot pass
  silently.

## [1.2.0] — 2026-07-31

Structure shading, and a fix for an ambient-occlusion control that never
worked on Blender 5.0.

### Added
- **Structure material styles**: Matte, Plastic, Glossy, Mirror and Glass, with
  an optional roughness override. *Glossy* -- a smooth surface plus a clear
  coat -- is what puts a highlight and a darker terminator on every atom, and
  is what makes a white hydrogen read against a white page.
- **Max atom brightness**, exposing the light-background contrast clamp that
  was previously fixed at 0.90 luminance.
- **Atom opacity**, so the structure can be made partly transparent inside a
  surface.
- **Lighting contrast**, dimming the fill and back lights relative to the key
  for deeper shading.
- The Chemcraft preset now also sets Glossy, contrast 0.55, ambient occlusion
  and a thin outline.

### Fixed
- **Ambient occlusion did nothing in Blender 4.2+.** The add-on set
  `use_gtao`/`gtao_distance`, which EEVEE Next removed; both assignments were
  inside `hasattr` guards, so they were silently skipped and the UI control had
  no effect. Occlusion now drives **Fast GI** in `AMBIENT_OCCLUSION_ONLY` mode
  with ray tracing enabled and sample counts raised above the viewport
  defaults, while the legacy path is kept for older Blender.
- The material name now encodes palette, style, roughness, opacity and
  brightness clamp, so changing any of them can no longer reuse a material
  built for the previous settings.

### Verified
- Full-resolution HOMO and LUMO figures (2400x1900, outline on) build in 0.7 s
  and render in ~4 s.
- Two new smoke-test steps: every material style registers and yields a
  distinct roughness, and the AO toggle demonstrably changes a renderer
  setting.

## [1.1.0] — 2026-07-31

Figure-style additions for matching published orbital figures.

### Added
- **Element colour palettes.** `chemcraft` (near-black carbon, saturated
  heteroatoms, warm metals) and `dark_background` alongside the Jmol default.
  Each is a set of per-element overrides, so unlisted elements keep their
  familiar colour.
- **Orange/green orbital phases** (`orange_green`, plus `green_orange` for the
  swap) — the Chemcraft and GaussView convention. Every phase pair now
  carries a description, and the colourblind-safe ones are flagged in the UI.
- **Hydrogen size control**, scaling hydrogen spheres independently so they
  read as balls rather than dots in ball-and-stick figures.
- **Atom labels on the atoms.** Element symbol, symbol+number or bare number;
  placed on the sphere facing the camera or offset above it; automatic
  black/white contrast per atom; filters to skip hydrogens or to label only
  chosen elements or indices. Labels are lifted toward the viewer after the
  camera is framed, so they are never buried inside a sphere.
- **Figure title**, a large heading such as `HOMO` in the top-left, separate
  from the panel label and offset automatically when both are used.
- **Phase-swatch toggle**, so the +/- key can be dropped while keeping the
  caption.
- **Style presets**: Chemcraft/GaussView, Jmol default, Colourblind-safe and
  Dark presentation, from one button in the Structure panel.

### Fixed
- Property annotations that referenced a module global inside a comprehension
  *body* failed to register. Blender re-evaluates annotations as strings
  (`from __future__ import annotations`), and only the outermost iterable of a
  comprehension is evaluated in the enclosing scope. Every dynamic enum item
  list is now precomputed at module level, matching the pattern the existing
  colour-map list already used.

### Verified
- 155 tests pass, including new checks that the Chemcraft palette darkens
  carbon, that unlisted elements fall back to Jmol, and that `green_orange` is
  exactly `orange_green` swapped.
- Rendered HOMO/LUMO and structure figures against the supplied reference.

## [1.0.1] — 2026-07-30

Fixes for cube generation, all found by running the real workflow rather than
the test suite.

### Fixed
- **Density and spin-density cubes were never generated.** After choosing a
  stored-density plot type, `orca_plot` asks *"The default name of the density
  would be: <stem>.scfr / Is this the one you want (y/n)?"*. The adapter did
  not answer it, so the next keystroke was eaten as a filename and, with stdin
  then exhausted, `orca_plot` looped on "Invalid input" until the 60-minute
  timeout — 163 million lines in one observed run. The confirmation is now
  sent. Molecular-orbital plots were unaffected; they never reach that prompt.
- **Spin density was requested from whichever job was selected**, which after a
  scan is the closed-shell reference. A closed-shell wavefunction stores no
  spin density, so the request could not be satisfied. It is now routed to an
  open-shell job automatically, and the caption names that job with its charge
  and multiplicity so a reader is never left assuming it belongs to the
  selected calculation.
- **Availability is now checked before launching anything.** Stored densities
  are read from `<stem>.densitiesinfo` (a closed-shell job lists only `scfp`;
  an open-shell one also lists `scfr`), so an impossible request is refused in
  ~0 s with an explanation instead of being handed to `orca_plot`.

### Added
- **Stall detection for every external tool.** A line repeating more than 400
  times aborts the run within seconds and reports
  `STALLED: the program repeated '...'`, with the keystrokes that were sent.
  Captured output is capped at 4 MB, so a runaway tool can no longer exhaust
  memory — the previous code accumulated all stdout without limit.
- `orca_plot` plot type 43, *Electrostatic Potential*, is now known to the
  adapter.
- Three regression tests: the density-confirmation keystroke, parsing
  `.densitiesinfo`, and a deliberately looping subprocess that must be killed
  in seconds.

### Verified
- Spin density from `PdL1_fukui_Nm1`, NGRID 80: 20.6 s, integrating to
  **0.9968 electrons** — exactly the one unpaired electron of a doublet.
- Electron density, NGRID 80: 21.5 s. Molecular orbital, NGRID 80: 1.0 s.
- Requesting spin density from the closed-shell job is refused in 0.00 s.
- 152 tests pass; the Blender smoke test passes 11/11.

## [1.0.0] — 2026-07-30

First release. Developed and verified against Blender 5.0.1, ORCA 6.1.1 and
Multiwfn 2026.7.15 on Windows 10, using a real 87-atom Pd(II) bis(thiourea)
complex (`C36H42N4O2PdS2`, PBE0-D3BJ/def2-SVP with def2-TZVP on Pd).

### Project handling
- Read-only folder scan with job grouping by basename, honouring compound
  suffixes (`.molden.input`, `.out.ABS.dat`, `.property.txt`,
  `.TDDFTGuess.gbw`).
- N / N+1 / N−1 / TD-DFT roles assigned from electron counts and charges in the
  ORCA outputs, not from filenames; the evidence is reported.
- ORCA's per-element `<job>_atomNN` Hirshfeld helper jobs recognised as
  fragments and excluded from role assignment.
- Non-ORCA `.log`/`.out` files and non-calculation file groups excluded.
- Capability analysis: every visualisation reports ready / can-be-generated /
  unavailable, and an unavailable one always states what is missing.
- Content-hash cache with staleness detection; machine-readable provenance
  manifest.

### Structure
- Native atom and bond rendering with no dependency on Molecular Nodes.
- Ball-and-stick, licorice, space-filling and wireframe styles; per-element
  Jmol/CPK colours and covalent/van der Waals radii for Z = 1–103.
- Bond perception from ORCA Mayer bond orders when available, with
  element-aware distance rules as fallback: separate metal and hydrogen
  tolerances, a donor-atom requirement for metals, a coordination-number cap,
  and one bond per hydrogen.
- Single, double, triple, aromatic and dashed coordination bond styles; ring
  membership from exact bridge detection.
- Manual bond add/remove/retype.
- Principal-axis, best-fit-plane and locked orientations; the plane mode orients
  the molecule to face the default camera.

### Scalar fields
- Gaussian cube reader handling bohr/angstrom per axis, orbital cubes with the
  extra MO record, full axis vectors (non-orthogonal and rotated grids),
  multiple datasets, large files, and truncated or malformed files with
  actionable errors.
- Vectorised marching cubes in numpy: watertight indexed meshes, outward
  winding, correct on skewed lattices. Validated against an analytic sphere to
  better than 0.3% in volume and 0.15% in area.
- Trilinear interpolation exact for linear fields and at grid nodes, on any
  lattice; controlled resampling with a recorded provenance entry.
- Preview mode by grid striding (a genuine coarse isosurface, not a smoothed
  one); optional Taubin smoothing, off by default and recorded when used.

### Properties
- Molecular orbitals: HOMO/LUMO from occupations (ECP-safe), arbitrary index or
  HOMO/LUMO offset, alpha and beta, generated on demand via `orca_plot` with
  verification that the produced cube is the requested orbital.
- Electron density (single surface) and spin density (signed pair).
- MEP/ESP: density isosurface coloured by the ESP sampled at its vertices, with
  automatic grid compatibility checking and resampling, robust on-surface
  colour range, lockable range, units in a.u./eV/kcal, and a labelled colour bar.
- Atomic charges: Mulliken, Löwdin, Hirshfeld, CHELPG, MBIS and Multiwfn
  Hirshfeld, kept strictly separate, with selective labelling, difference mode
  and CSV export.
- Fukui functions f⁺, f⁻, f⁰ and the dual descriptor, condensed and volumetric,
  with validation of atom order, geometry, electron counts, charges,
  multiplicities and level of theory before any subtraction.
- TD-DFT spectra with Gaussian or Lorentzian broadening area-normalised to the
  same integrated intensity, broadened on a linear energy grid, exported as
  publication SVG plus CSV; supports both ORCA 6 and ORCA ≤5 absorption tables.
- Excited-state densities: NTOs, difference, attachment/detachment, transition
  densities and NDOs from ORCA cubes.
- QTAIM: critical points, properties and bond paths from Multiwfn, with
  distinct shapes per type, Poincaré–Hopf consistency checking, and traced
  paths distinguished from clearly-labelled proxies.
- NCI/RDG: RDG isosurface coloured by sign(λ₂)ρ with a density cutoff,
  lockable range, volume-by-band quantification and an SVG scatter plot.

### Rendering
- Orthographic camera by default, projected-extent framing, saved presets.
- Neutral studio/flat/rim lighting scaled to the molecule.
- White, transparent, dark and custom backgrounds; Standard view transform by
  default so colour maps render faithfully.
- Colour bars and legends built as scene geometry, stating units and the
  physical meaning of each end.
- Background-aware element contrast so white hydrogens stay visible on a white
  page.
- Figure isolation so unrelated scene objects stay out of the render.
- Collision-free filenames encoding compound, property, state, orbital and
  settings; a `_render.json` sidecar with DPI and physical size.
- Batch rendering across folders with locked isovalue, colour range,
  orientation and camera.

### Safety
- External tools are never launched through a shell; arguments are always
  passed as a list, so paths with spaces need no quoting.
- Every external run has a timeout — `orca_plot` and Multiwfn loop forever on
  invalid input once stdin reaches EOF.
- Success is decided by the expected output file existing, not by the exit code.
- Source calculation folders are only ever read; tools run on copies inside the
  cache, preserving the gbw stem that ORCA 6 needs to find its `.densities`
  companions.
- Long work runs on a worker thread; Blender data is only touched on the main
  thread. Cancellable with Esc.
- Versioned adapters for `orca_plot` (ORCA 5 and 6 menu maps) and Multiwfn.

### Testing
- 149 automated tests: cube parsing and units, non-orthogonal grids,
  interpolation, resampling, isosurface geometry against analytic solutions,
  ESP mapping, Fukui sign conventions, ORCA and Multiwfn parsing, discovery,
  manifests, caching, Windows paths, and integration tests against real ORCA
  data that assert the source folder is unmodified.
- Blender background smoke test covering install, scan, structure, isosurface,
  ESP, QTAIM, spectrum, render and manifest.

### Notes on bugs found and fixed during development
These were caught by the test suite or by inspecting real renders, and are
recorded because they are the kind of error that silently produces a wrong
figure:

- The cartesian gradient on a skewed lattice used the transpose of the inverse
  axis matrix — correct only for diagonal lattices.
- The reader rejected cubes whose second comment line was blank, which is legal.
- NCI cube role detection tested the absolute maximum of sign(λ₂)ρ, which
  reaches several hundred a.u. at a nucleus; it now uses the sign distribution
  and a robust percentile.
- Legend geometry inherited Blender's default parent-inverse matrix and landed
  in world space instead of the camera plane.
- "Best-fit plane" orientation produced an edge-on view under the default front
  camera.
- Marching-cubes triangle winding was inverted, giving inward-facing normals.
