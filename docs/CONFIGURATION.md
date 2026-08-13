# Configuration guide

Open **Edit ▸ Preferences ▸ Add-ons ▸ Quantum Chemistry Renderer**, or use the
**External Tools** panel in the sidebar and press *Open Preferences*.

---

## 1. External tools

ORCA and Multiwfn are separate programs under their own licences. They are
never bundled, downloaded or redistributed by this add-on — it only launches a
copy that you installed.

### Auto-detection

**Auto-detect** searches, in order:

1. the `ORCA_DIR` / `ORCA_PATH` and `Multiwfnpath` environment variables,
2. `PATH`,
3. common Windows locations: `C:\ORCA*`, `C:\Program Files\ORCA*`,
   `C:\Multiwfn*`, `C:\Program Files\Multiwfn*`, `%USERPROFILE%\Multiwfn*`,
   including one level of subfolders (Multiwfn ships inside a
   `Multiwfn_<date>_bin_Win64` folder).

Then press **Validate**: this checks each path exists and is executable, runs
`orca` and `Multiwfn` once to read their version strings, and stores them for
the manifest.

### Fields

| Field | What to point it at | Needed for |
|---|---|---|
| **ORCA folder** | the folder containing `orca.exe`, e.g. `C:\ORCA_6.1.1` | resolves all `orca_*` utilities |
| `orca_plot` | override only if it is not in the ORCA folder | generating cube files from `.gbw` |
| `orca_2mkl` | " | Molden files for Multiwfn |
| `orca_2aim` | " | `.wfn` files for QTAIM |
| `orca_mapspc` | " | ORCA-broadened spectra |
| **Multiwfn** | the executable, e.g. `C:\Multiwfn\Multiwfn_2026.7.15_bin_Win64\Multiwfn.exe` | QTAIM topology, NCI/RDG, CDFT |
| **VMD** *(optional)* | `vmd.exe` | cross-checking results in an established viewer |

Spaces in paths are fine everywhere: arguments are always passed to
`subprocess` as a list and a shell is never used, so nothing is ever re-parsed.

### Multiwfn setup

Multiwfn reads `settings.ini` from its own folder or from the working
directory. The add-on copies the one beside the executable into each work
folder, so your Multiwfn configuration (memory, thread count, grid quality) is
honoured.

If Multiwfn cannot find `settings.ini` it falls back to defaults and may ask
questions the keystroke script does not answer — which shows up as a timeout.
See [TROUBLESHOOTING.md](TROUBLESHOOTING.md).

### Version differences

Menu numbering moves between releases. `orca_plot` in ORCA 6.1 exits with
**12** and generates with **11**; in ORCA 5 those were **11** and **10**. The
adapters carry a menu map per major version and pick one from the detected
version, defaulting to the newest. If a menu sequence fails, the exact
keystrokes sent and the program's own output are shown in the error and stored
in the manifest, so a version mismatch is diagnosable rather than mysterious.

---

## 2. Storage

### Cache folder

Defaults to
`%APPDATA%\Blender Foundation\Blender\5.0\datafiles\quantum_chem_renderer`.
Every project gets a subfolder named after it, containing:

```
<project>/
  qcr_manifest.json     provenance record
  cache_index.json      content-hash index
  cube/                 generated cube files
  qtaim/  nci/  work/   external-tool work folders
  figures/  tables/     default output location
```

**Your calculation folder is only ever read.** Everything generated goes here.

### Cache behaviour

Entries are keyed by the **content signatures of their inputs** plus a hash of
the settings that produced them. Regenerating a cube, editing a source file or
changing the grid size invalidates exactly the entries that depend on it.

* **Purge Stale** — delete entries whose sources changed.
* **Clear Cache** — delete everything generated for this project.

Files under 32 MB are hashed whole; larger ones by size, mtime and their first
and last megabyte, which is enough to notice a regenerated cube.

Set **Cache size warning** to be told when the cache grows past a threshold —
cube files are large (a 100³ grid is about 14 MB).

---

## 3. Limits

| Setting | Default | Purpose |
|---|---|---|
| **Max cube points** | 40,000,000 | refuse to load a cube larger than this rather than exhaust memory |
| **Preview target points** | 2,500,000 | previews decimate the grid to about this many voxels |
| **Default cube grid** | 80 | grid intervals passed to `orca_plot`; 80³ is a good compromise, 120³ for publication |
| **External tool timeout** | 60 min | abort a tool that runs longer |
| **Confirm before running external tools** | on | ask before launching ORCA or Multiwfn |

A 100³ cube is ~14 MB and loads in well under a second. A 200³ cube is
~110 MB and takes a few seconds; raise the timeout and expect a longer
`orca_plot` run.

Measured generation times at NGRID 80 for an 87-atom complex with 874 basis
functions: ~1 s for a molecular orbital, ~20 s for an electron or spin density
(these first read the stored density from the `.densities` file). One cube at
NGRID 80 is 7.3 MB.

Previews decimate by **striding**, not averaging, so a preview is a genuine
coarse isosurface rather than a smoothed one that would shift lobes.

---

## 4. Output

In **Camera and Lighting**:

* **Output folder** — defaults to `<cache>/<project>/figures`.
* **Filename** — a template. Placeholders: `{compound}` `{property}`
  `{state}` `{orbital}` `{settings}` `{isovalue}` `{scheme}` `{date}`.
  `{settings}` expands to the parameters that change the picture, e.g.
  `iso0.03_front` or `d0.002_esp-0.043_0.043_front`.
* **Overwrite existing** — off by default; `name.png` becomes `name_001.png`
  rather than destroying an earlier figure.
* **Isolate figure** — on by default; hides objects the add-on did not create
  while rendering, so the default cube in a fresh Blender file stays out of
  your figure. Nothing is deleted and visibility is restored afterwards.

Each render writes a `_render.json` sidecar with pixel size, DPI and the
physical size in mm and inches. Blender does not write a DPI tag into PNG or
TIFF, so this is how a "300 dpi" claim stays verifiable.

---

## 5. Reproducing someone else's figure

The manifest holds everything needed:

* `sources` — every input with a content hash,
* `commands` — every external invocation with its full argv, stdin keystrokes,
  exit status and output tail,
* `operations` — every resampling and field combination, with the expression,
* `figures` — the settings for each rendered image,
* `validation` — checks that passed or failed.

See [example_manifest.json](example_manifest.json).
