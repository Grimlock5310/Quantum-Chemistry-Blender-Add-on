# Implemented features, limitations and test results

Version 1.3.0. Everything below was verified on **Blender 5.0.1**,
**ORCA 6.1.1** and **Multiwfn 2026.7.15** on **Windows 10**, against a real
87-atom Pd(II) complex (`C36H42N4O2PdS2`, PBE0-D3BJ/def2-SVP with def2-TZVP on
Pd, gas phase, 352 electrons with a def2 ECP on Pd).

---

## 1. Feature status

| Requested | Status | Notes |
|---|---|---|
| HOMO, LUMO, arbitrary orbitals | **Done** | frontier orbitals from occupations, ECP-safe; α/β for unrestricted; generated via `orca_plot` and verified against the request |
| Electron density | **Done** | single surface (non-negative quantity) |
| Spin density | **Done** | signed pair; offered only when an open-shell job exists |
| MEP / ESP surfaces | **Done** | density isosurface coloured by ESP sampled at its vertices; grid mismatch resampled and recorded |
| Atomic charges | **Done** | Mulliken, Löwdin, Hirshfeld, CHELPG, MBIS, Multiwfn Hirshfeld; never mixed |
| Fukui functions, dual descriptor | **Done** | condensed and volumetric, with full compatibility validation |
| TD-DFT spectra | **Done** | ORCA 6 and ≤5 tables; Gaussian/Lorentzian; SVG + CSV |
| Natural transition orbitals | **Partial** | rendered from ORCA-generated NTO cubes; the add-on does not drive `orca_plot`'s CIS menus automatically |
| Natural difference orbitals | **Partial** | same as NTOs |
| Attachment / detachment / transition / difference densities | **Partial** | same as NTOs |
| QTAIM critical points and bond paths | **Done** | from Multiwfn; Poincaré–Hopf checked; traced paths vs labelled proxies |
| NCI / RDG surfaces and plots | **Done** | isosurface + scatter, density cutoff, lockable range |
| Native structure rendering (no Molecular Nodes) | **Done** | four styles, Mayer-based bonding, manual edits |
| Batch rendering with identical settings | **Done** | locked isovalue, colour range, orientation, camera |
| Project manifest and provenance | **Done** | sources with hashes, commands, operations, figures, validation |
| Background processing, cancellable | **Done** | worker thread + modal operator; Esc cancels |
| Versioned external-tool adapters | **Done** | ORCA 5/6 `orca_plot` menu maps; Multiwfn keystroke scripts as data |

### Partial items, explained

Attachment/detachment, transition and difference densities and NTOs are
**rendered** correctly from cube files, with state labels, weights and the
correct sign convention. What is not automated is *driving* `orca_plot`'s
CIS/TD-DFT submenus (items 6 and 7) to produce those cubes, because those
submenus prompt for state and density selections whose numbering varies with
the calculation type, and a wrong answer there produces a plausible-looking
cube of the wrong quantity. Rather than guess, the panel names the exact menu
and the `.cis` file needed, and uses whatever cubes it finds. This is the one
place where the workflow is not fully one-click, and it is deliberate.

---

## 2. Test results

```
python run_tests.py

Ran 155 tests
OK (skipped=20)
```

The 20 skipped tests are the optional integration checks, which require an
authorized real ORCA project supplied through `--integration` or
`QCR_TEST_PROJECT`. The self-contained unit and numerical tests all pass. With
the authorized development integration project supplied, 154 tests pass and
one data-dependent Hirshfeld comparison is skipped because that dataset does
not contain the required N+1/N-1 Hirshfeld charges.

### Coverage by area

| Area | Tests | Representative assertions |
|---|---|---|
| Cube parsing and units | 11 | bohr and angstrom forms of the same field parse identically; truncated files raise a named error; orbital cubes carry their MO record |
| Non-orthogonal grids | 5 | index↔cartesian round-trip; voxel volume equals \|det\|; cartesian gradient of a linear field on a sheared lattice equals its coefficients |
| Interpolation | 5 | exact for linear fields and at nodes, on orthogonal and skewed lattices |
| Resampling | 9 | identity resample bit-exact; linear field resampled exactly; disjoint boxes refused |
| Marching cubes | 12 | sphere volume/area within 0.3%/0.15%; watertight and manifold; outward winding; skewed lattice; ± lobes mirror-symmetric and each lands on its isovalue |
| ESP mapping | 6 | surface near +q samples V > 0 and near −q samples V < 0; mapped values vary (not an ESP isosurface) |
| NCI | 6 | role detection; cutoff suppresses the surface; blue = attractive; deterministic scatter |
| Colour conventions | 3 | every convention has both signs in long and short form; charge convention not inverted |
| ORCA parsing | 17 | version, charge, multiplicity, electrons, geometry, orbitals, three charge schemes summing to the total charge, Mayer orders, both absorption-table layouts |
| Spectra | 6 | ∫ε dν̃ = 2.3148e8·f for both line shapes; measured FWHM matches the requested one to 1% |
| Fukui | 8 | f⁺/f⁻ signs; sum rule; Δf = f⁺ − f⁻; wrong electron count rejected; mixed theory warned |
| Multiwfn parsing | 7 | CP types and positions; character classification; Poincaré–Hopf; path proxy passes through the BCP; CDFT tables kept separate |
| Geometry and bonding | 11 | no H–H; Mayer takes priority; metals bond to donors only; coordination-number cap; ring detection; plane orientation faces the camera; sign stability |
| Discovery | 10 | roles from electron counts even when filenames lie; non-ORCA logs ignored; fragment jobs excluded; missing capabilities explain themselves |
| Paths (Windows) | 9 | invalid characters, reserved names, length limits, case-insensitive comparison, collision-free output names, long-path prefix |
| Manifest and cache | 6 | JSON round-trip; staleness on content change; settings change the cache key |
| Tool safety | 5 | `shell=` never passed (checked via AST); menu maps differ between ORCA 5 and 6 |
| Integration (real data) | 20 | source folder unmodified; HOMO = NEL/2 − 1 with an ECP; cube geometry matches the output; isosurfaces land on their isovalue; one NCP per atom; BCPs lie between their atoms; no hydrogen with two bonds |

### Blender smoke test

```
install and enable add-on    PASS  bl_ext.user_default.quantum_chem_renderer
panels registered            PASS  9 panels
scan project                 PASS  14 job(s), 12 cube(s), 14 of 14 visualisations available
build structure              PASS  6 atom object(s), 10416 polygons
structure material styles    PASS  five styles registered and distinct
colour management            PASS  authored sRGB converted to linear input
ambient occlusion            PASS  toggle reaches EEVEE Fast GI
build isosurface             PASS  HOMO: 2 object(s), 9180 triangles
build ESP-mapped surface     PASS  49156 triangles, colour attribute present
build QTAIM scene            PASS  2 critical-point object(s)
build spectrum               PASS  CSV + SVG + stick CSV
render                       PASS  PNG written
manifest                     PASS  5 sources, 2 figures
save .blend                  PASS
14 passed, 0 failed
```

### Scientific cross-checks against the reference pipeline

The authorized development test project supplies CSV exports produced by
independent reference analysis scripts. The add-on's parsers reproduce them
exactly; those source calculations and CSV files are not distributed in the
public repository:

| Quantity | Result |
|---|---|
| HOMO/LUMO indices and gap | 175 / 176, 4.2409 eV — matches |
| Mulliken, Löwdin, Hirshfeld charges (87 atoms) | match to all printed digits |
| QTAIM ρ and ∇²ρ for 99 BCPs | 0 mismatches out of 99 |
| Condensed Fukui f⁺, f⁻, Δf (87 atoms) | 0 mismatches |
| TD-DFT states, energies, wavelengths, oscillator strengths | 20/20 match |
| Molecular formula from the parsed geometry | `C36H42N4O2PdS2` — matches |

Marching cubes is checked against closed-form geometry rather than another
implementation: for a sphere of radius 2 Å the extracted mesh gives
V = 33.43 Å³ (exact 33.51, −0.24%) and A = 50.20 Å² (exact 50.27, −0.13%),
with zero non-manifold and zero boundary edges, and the same within 0.3% on a
sheared lattice.

---

## 3. Known limitations

**External programs are required for anything not already on disk.** The
add-on renders what exists and orchestrates ORCA/Multiwfn for the rest; it
never computes chemistry itself.

**`.gbw` is never parsed directly.** It is a proprietary binary format;
`orca_plot`, `orca_2mkl` and `orca_2aim` are the supported route.

**NTO and excited-state cube generation is not automated.** See §1.

**QTAIM bond paths are traced only if Multiwfn exported them.** Otherwise the
add-on draws proxies through each BCP, tagged and labelled as not traced. It
does not integrate gradient paths itself.

**Multiwfn menu numbering can differ between releases.** The canned analyses
(topology, NCI, CDFT) use the numbering current in 2026.7.15. If a menu moved,
the error shows the exact keystrokes sent so the script can be corrected; a
manually produced `CPprop.txt` or cube pair is always used directly.

**Multiwfn's default NCI grid is coarse.** "Medium quality" is about 500k
points, which gives sparse-looking RDG surfaces. Use high quality for
publication figures.

**No independent validation against VMD/ChimeraX/AIMAll was performed.** The
numerical checks above are against analytic solutions and against the
reference CSVs shipped with the test data. Rendering was compared visually
against the expected chemistry (square-planar Pd, correct Pd–S vs Pd–O
bonding, HOMO localised on the metal-chelate core) but not pixel-for-pixel
against another renderer. The manifest records everything needed for such a
comparison, and derived fields can be written back out as cube files for
loading into another viewer.

**Poincaré–Hopf fails on the shipped test data (sum = 2, expected 1).** This is
a property of that CP search, not of the add-on: the search used only nuclear
and atom-pair-midpoint starting points. It is reported rather than hidden, and
the add-on's own topology run includes triangle-centre searches.

**Cycles is available but EEVEE is the default.** All timings and figures here
are EEVEE. Glass surfaces and physically accurate ambient occlusion look better
in Cycles at a higher render cost.

**Tested on Windows only.** The code has no Windows-specific logic outside
`qcr/paths.py`, which degrades gracefully elsewhere, but Linux and macOS are
untested.

---

## 4. Deviations from the original specification

1. **2-D plots are SVG-first.** Spectra and NCI scatter plots are written as
   vector SVG by a dependency-free plotter, sized in millimetres with real
   point sizes, rather than rasterised through Blender. SVG is resolution
   independent and accepted by every journal; matplotlib is not available
   inside Blender and bundling a rasteriser would add a dependency for a worse
   result.

2. **No third-party marching-cubes dependency.** The spec allowed installing
   one. Instead the algorithm is implemented in vectorised numpy, which removes
   the installation and licensing question entirely and is validated against
   analytic geometry. Blender's volume/OpenVDB objects were considered and not
   used: they render volumetrically rather than producing the explicit
   triangle mesh that publication isosurfaces need, and they do not support
   non-orthogonal grids.

3. **A `bond-path proxy` concept was added.** The spec forbids reimplementing
   QTAIM topology, which this respects. But a figure with critical points and
   no connecting curves is hard to read, so an explicitly-labelled geometric
   proxy is offered, tagged in the object, the legend and the manifest.

4. **`isolate_figure` and background-aware element colours were added.** Both
   came from inspecting real renders: the default startup cube appeared in
   figures, and pure-white hydrogens vanished against a white page.

5. **Poincaré–Hopf checking was added.** Not requested, but it is the standard
   consistency test for a CP search and costs nothing.

6. **The manifest records numerical operations, not just files.** Every
   resampling and every field combination is stored with its expression, so a
   density difference is traceable.
