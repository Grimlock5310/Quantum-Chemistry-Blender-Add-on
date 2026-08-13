# Quantum Chemistry Renderer

A standalone Blender add-on that turns an ORCA calculation folder into
publication-quality figures: molecular orbitals, densities, MEP/ESP surfaces,
atomic charges, Fukui functions and the dual descriptor, TD-DFT spectra and
excited-state densities, QTAIM topology, and NCI/RDG surfaces.

It does **not** depend on Molecular Nodes or any other add-on. The only
runtime dependency is numpy, which ships inside Blender.

Verified end to end on **Blender 5.0.1**, **ORCA 6.1.1** and
**Multiwfn 2026.7.15** on Windows 10, against a real 87-atom Pd(II) complex.

---

## What it does

Point it at a folder, press **Scan**, and it tells you what it found and what
each figure needs:

```
Project: PdL1
115 file(s) scanned, 14 job(s) identified.

  PdL1_sp        [N]      PBE0-D3BJ/def2-SVP/def2-TZVP (gas phase)
                          charge 0, mult 1, 352 electrons
                          HOMO 175 / LUMO 176, gap 4.241 eV
  PdL1_fukui_Np1 [N+1]    charge -1, mult 2, 353 electrons
  PdL1_fukui_Nm1 [N-1]    charge +1, mult 2, 351 electrons
  PdL1_tddft     [tddft]  20 excited states

Visualisations:
  [ready           ] HOMO isosurface        Ready. Source: PdL1_HOMO.cube
  [ready           ] MEP / ESP mapped surface
  [can be generated] Fukui functions f+/f-/Δf (3-D)
  [unavailable     ] Spin density           Missing: an unrestricted
                     calculation; the reference job is closed-shell, so the
                     spin density is identically zero
```

The N/N+1/N-1 assignment comes from the **electron counts in the outputs**, not
from filenames. Nothing is invented: an unavailable figure always says what is
missing.

---

## Installation (Windows, Blender 5.0)

1. Download or build `quantum_chem_renderer-1.3.0.zip` (see *Building* below).
2. In Blender: **Edit ▸ Preferences ▸ Add-ons ▸ ⌄ ▸ Install from Disk…**
3. Select the ZIP. The add-on installs as an extension and enables itself.
4. Open the 3D viewport sidebar with **N** and pick the **QC Renderer** tab.

The add-on requires Blender **4.2 or newer** (it ships a
`blender_manifest.toml`) and is developed and tested against **5.0**.

No separate Python installation is needed. Nothing is downloaded at runtime.

### Building the ZIP from source

```bash
python build_zip.py
```

Writes `dist/quantum_chem_renderer-<version>.zip` and prints its SHA-256. Any
Python 3.8+ works; Blender's own interpreter is at
`C:\Program Files\Blender Foundation\Blender 5.0\5.0\python\bin\python.exe`.

---

## External programs

ORCA and Multiwfn are **not** bundled — they are separate programs under their
own licences. The add-on only launches a copy you installed.

Everything already present as a file works with no external tools at all.
Tools are needed only to *generate* something that is missing:

| To generate | Needs |
|---|---|
| cube files from a `.gbw` | `orca_plot` |
| a `.wfn` for QTAIM | `orca_2aim` |
| a Molden file | `orca_2mkl` |
| a broadened spectrum via ORCA | `orca_mapspc` |
| QTAIM topology, NCI/RDG cubes, CDFT | Multiwfn |

Set the paths in **Preferences ▸ Add-ons ▸ Quantum Chemistry Renderer**, or
press **Auto-detect**. See [docs/CONFIGURATION.md](docs/CONFIGURATION.md).

---

## Quick start

1. **Project** panel → choose your ORCA folder → **Scan Project**.
2. **Detected calculations** shows every job and every figure's status.
3. **Property** panel → pick e.g. *Molecular orbital* → **HOMO**.
4. **Preview** for a fast decimated surface, **Full** for the final one.
5. **Camera and Lighting** → set resolution and DPI → **Render Figure**.

Figures are written with self-describing, collision-free names:

```
PdL1_orbital_HOMO_iso0.03_front.png
PdL1_orbital_HOMO_iso0.03_front_render.json     <- pixels, DPI, physical size
```

A `qcr_manifest.json` in the cache folder records every source file with a
content hash, every external command, every grid resampling and every figure
setting. See [docs/example_manifest.json](docs/example_manifest.json).

---

## Running the tests

```bash
"C:\Program Files\Blender Foundation\Blender 5.0\5.0\python\bin\python.exe" run_tests.py
```

155 tests covering cube parsing and units, non-orthogonal grids, interpolation,
resampling, isosurface geometry against analytic spheres, ESP mapping, Fukui
sign conventions, ORCA and Multiwfn parsing, project discovery, manifests,
caching and Windows path handling.

Add real data (read-only; the suite asserts the folder is unchanged afterwards):

```bash
"…\python.exe" run_tests.py --integration "C:\path\to\PdL1"
```

## Blender smoke test

Installs the ZIP, scans a project, builds structure / orbital / ESP / QTAIM,
writes a spectrum, renders a PNG and saves a `.blend` — all through the same
operators the UI uses:

```bash
"C:\Program Files\Blender Foundation\Blender 5.0\blender.exe" --background --factory-startup --python smoke_test.py -- --zip "dist\quantum_chem_renderer-1.3.0.zip" --project "C:\path\to\PdL1" --outdir "C:\path\to\out"
```

Exits non-zero if any step fails.

---

## Documentation

| Document | Contents |
|---|---|
| [docs/CONFIGURATION.md](docs/CONFIGURATION.md) | ORCA and Multiwfn paths, cache, limits |
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | Every visualisation, step by step |
| [docs/CONVENTIONS.md](docs/CONVENTIONS.md) | Equations, units, isovalues, sign and colour conventions |
| [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) | Symptoms, causes, fixes |
| [docs/STATUS.md](docs/STATUS.md) | Implemented features, limitations, test results |
| [docs/CHANGELOG.md](docs/CHANGELOG.md) | Release history |

---

## Layout

```
quantum_chem_renderer/
  blender_manifest.toml      extension manifest (Blender 4.2+)
  __init__.py                registration
  qcr/                       chemistry core -- never imports bpy
    cube.py                  Gaussian cube reader/writer, Grid
    grids.py                 compatibility checks, resampling, field algebra
    isosurface.py            vectorised marching cubes
    geometry.py              molecules, bond perception, orientation
    orca_out.py              ORCA output parser
    multiwfn_out.py          CPprop.txt, CDFT.txt, path exports
    fukui.py  nci.py  spectra.py  colormaps.py  svgplot.py
    discovery.py             folder scan and capability analysis
    tools.py                 external-tool adapters (no shell, ever)
    cache.py  manifest.py  paths.py  elements.py  units.py
  blender/                   Blender integration
    props.py prefs.py ui.py ops.py ops_render.py jobs.py state.py
    builder.py               worker-thread data preparation
    scene_builder.py         main-thread scene construction
    build_structure.py build_surface.py build_qtaim.py
    materials.py scene_setup.py legend.py
tests/                       unit + integration tests and fixtures
docs/                        documentation
build_zip.py  smoke_test.py  run_tests.py
```

The `qcr` package has no Blender dependency, which is what makes the numerical
core testable outside Blender — where scientific correctness has to be
established.

## Citation and licence

The add-on is GPL-3.0-or-later. See [LICENSE](LICENSE) for the complete licence,
[CITATION.cff](CITATION.cff) for software citation metadata, and
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for external-program and
scientific-method attribution. ORCA, Multiwfn and VMD are separate programs
under their own terms and are never redistributed here.
"# Quantum-Chemistry-Blender-Add-on" 
"# Quantum-Chemistry-Blender-Add-on" 
