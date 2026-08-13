# Troubleshooting

Errors from external programs are shown with the **exact command**, the working
directory, the keystrokes sent and the tail of the program's own output. The
same record is stored in the manifest under `commands`.

---

## Installation

**The add-on does not appear after installing the ZIP.**
The ZIP must contain a single top-level folder `quantum_chem_renderer/` holding
`blender_manifest.toml`. Rebuild with `python build_zip.py`; do not zip the
contents of the folder without the folder itself.

**"Add-on requires a newer Blender version".**
The manifest declares `blender_version_min = "4.2.0"`. On 4.1 and earlier the
extension system does not exist — use Blender 4.2 or newer; 5.0 is what this is
developed against.

**Panels missing after enabling.**
Open the sidebar with **N** and look for the **QC Renderer** tab. If it is
absent, check the system console (**Window ▸ Toggle System Console**) for a
registration error.

---

## Scanning

**"No project scanned."**
Press **Scan Project** first. The path must exist and be a folder.

**Some jobs are missing from the list.**
A group of files is a job only if it contains a `.out`, `.gbw`, `.wfn`, `.wfx`,
`.molden.input` or `.mkl`. A folder of only cube files shows them under cubes,
not as jobs. `.out`/`.log` files that are not ORCA output are ignored on
purpose.

**The wrong job was chosen as the reference.**
Roles come from electron counts. Choose the job manually in the **Job**
selector, and set the three species explicitly in the Fukui panel. If a job
has no `.out` its electron count is unknown and it cannot be classified.

**A job named `*_Np1` was not recognised as N+1.**
Its output disagrees with its name. The report shows the evidence, e.g.
"filename suggests N+1 but the output reports 352 electrons against 352 for the
reference". Trust the output, not the filename.

---

## External tools

**"orca_plot is required to generate this cube but is not usable."**
Set the ORCA folder in Preferences and press **Validate**.

**`orca_plot` fails with `CANNOT OPEN FILE: <job>.densitiesinfo`.**
ORCA 6 stores densities in companion files beside the `.gbw`, and resolves them
from the base name recorded *inside* the gbw. Copy `<job>.densities` and
`<job>.densitiesinfo` next to `<job>.gbw`, and **do not rename the gbw** — a
renamed copy fails with exactly this message. The add-on stages all companion
files automatically and preserves the stem; this error means the companions are
missing from the source folder.

**How long should generating a cube take?**
Measured on an 87-atom complex, 874 basis functions, default grid (NGRID 80):

| Cube | Time |
|---|---|
| molecular orbital | ~1 s |
| electron density | ~20 s |
| spin density | ~20 s |

Density-type cubes are slower because ORCA first reads the stored density from
the `.densities` file. At NGRID 120 expect roughly 3x those numbers. Anything
past a minute or two with no cube appearing is a stall, not slow arithmetic.

**An external tool stops responding.**
`orca_plot` and Multiwfn loop forever on "Invalid input" once stdin reaches
EOF -- observed at 163 million lines in 30 minutes. The add-on detects a line
repeating more than 400 times, aborts within seconds, and reports
`STALLED: the program repeated '...'`. Captured output is also capped at 4 MB
so a runaway tool cannot exhaust memory. The error lists the exact keystrokes
sent; compare them with your program's menu.

**"'<job>.gbw' does not contain a 'scfr' density."**
Spin density only exists for an unrestricted (open-shell) calculation. The
add-on reads `<job>.densitiesinfo` before launching anything, so this is
refused instantly rather than sent to `orca_plot`. If the project contains an
open-shell job the add-on routes there automatically and names it in the
figure caption; otherwise run the calculation with UKS and rescan.

**Multiwfn wrote no `CPprop.txt`.**
Menu numbering differs between Multiwfn releases. The error names the file that
was expected and shows the keystroke script. Adjust and run the analysis
manually, then rescan — a `CPprop.txt` in the folder is used directly.

**Multiwfn asks unexpected questions.**
It could not find `settings.ini`. Keep it beside the executable; the add-on
copies it into each work folder.

**A tool "failed" but the file exists.**
Success is decided by the expected output file existing, not by the exit code —
ORCA utilities return non-zero on a clean exit and zero after a fatal error. If
you still see a failure, the file name differs from what was expected; the
error lists what was found.

---

## Cube files

**"is truncated: expected N values … but found M".**
The file was cut short — an interrupted job or a failed copy. Regenerate it.
To inspect it anyway, the reader supports zero-padding, but a padded cube is
not a scientific result.

**"contains N values but the header describes only M".**
Header and body disagree by more than a trailing-junk margin. The add-on
refuses to guess which is right.

**"has X voxels … above the configured limit".**
Raise **Max cube points** in Preferences, or regenerate on a coarser grid.

**"is too short to be a cube file".**
Fewer than two comment lines. Blank comment lines are legal and accepted; a
missing line is not.

**The molecule is about 1.9× too large or too small.**
A bohr/angstrom problem. The sign of the voxel counts on lines 4–6 selects the
unit (positive = bohr, negative = angstrom). Check them against what wrote the
file.

**Cube geometry does not match the output geometry.**
The cube came from a different structure. The integration test checks this
explicitly; the add-on uses the cube's own atoms when they disagree with the
selected job.

---

## Surfaces

**"No isosurface at 0.03. The field range is …".**
The isovalue is outside the data range. The message quotes the actual range.
For orbitals try 0.02; for densities 0.002–0.02; for Fukui functions 0.001–0.005.

**The surface is a mass of specks.**
Enable **Remove specks**, or raise the isovalue. Very small isovalues on a
coarse grid produce grid noise rather than structure.

**The surface looks blocky.**
Switch **Resolution** from *Preview* to *Full*. If it is still blocky, the cube
itself is coarse — regenerate with a larger **Default cube grid** (120 or more
for publication).

**Preview and Full look different.**
Expected. Preview strides the grid, so it is a genuine coarse isosurface.
Judge final geometry only in Full.

**A surface hides the molecule.**
Normal for an ESP surface at 0.002 a.u. — it is the molecular surface. Use a
translucent or glass material, or raise the isovalue.

**The NCI surface is tiny or absent.**
Either the density cutoff is too small, or the input grid is too coarse.
Multiwfn's "medium quality" NCI grid is about 500k points; re-run at high
quality for a publication figure.

---

## Fukui functions

**"These calculations are not a valid N−1/N/N+1 set."**
The message lists exactly which check failed: electron counts, charges,
multiplicities, atom ordering, geometry RMSD, or level of theory. Fix the
inputs. **Strict validation** can be turned off, but then the numbers are your
responsibility.

**"Geometries differ (RMSD …)."**
A warning below 0.5 Å, a refusal above. The finite-difference definitions
assume a frozen geometry: run all three species as single points at the *same*
geometry.

**Condensed values differ from Multiwfn's.**
ORCA's and Multiwfn's Hirshfeld implementations differ slightly. The
integration test allows a mean deviation of 0.05 e and requires a correlation
above 0.95. Use one source consistently and say which in the caption.

**f⁺ − f⁻ does not exactly equal Δf in CDFT.txt.**
Multiwfn prints four decimals; the printed Δf is computed at full precision and
then rounded. Differences of ~1e-4 are rounding, not error.

---

## QTAIM

**"Poincaré–Hopf sum = 2, expected 1."**
The critical-point search is incomplete or has spurious points. Searching only
nuclei and atom-pair midpoints routinely misses ring and cage points. Re-run
the topology analysis including triangle-centre and pyramid-centre searches
(the add-on's own **Run Multiwfn Topology** does this). The figure is still
drawn; the caption and the manifest report the discrepancy.

**Critical points are invisible.**
They sit on the bond axis and are hidden inside the bond cylinders. Leave
**Thin structure** on, or increase **Point size** above the bond radius.

**Bond paths look like big loops.**
Those are proxies through BCPs of long contacts — typically genuine H···H or
metal···H interactions. Turn off **Allow path proxies** to show only traced
paths, or export real paths from Multiwfn.

**A BCP is assigned to the wrong atoms.**
Assignment uses the two nearest nuclei. It is unambiguous when the BCP lies
between its atoms, which is the normal case. Export traced paths for the
definitive connectivity.

---

## Rendering

**The default cube appears in my figure.**
Leave **Isolate figure** on: it hides objects the add-on did not create while
rendering. Nothing is deleted.

**Colours do not match the colour bar.**
Set **View transform** to **Standard**. Filmic and AgX apply tone mapping that
changes mapped colours.

**Carbon looks mid-grey instead of black.**
Versions before 1.3.0 assigned sRGB hex values directly to Blender's linear
Base Color, so every colour rendered lighter than authored -- a `#1A1A1A`
carbon came out around `#5A5A5A`. Update. If you set a custom colour yourself,
note that Blender colour pickers in the material properties are sRGB while
`default_value` in Python is linear.

**The structure looks flat and grey.**
Set **Material** to *Glossy* in the Structure panel, raise **Contrast** in
Camera and Lighting to about 0.5, and turn on **Outline**. The Chemcraft style
preset does all three.

**Ambient occlusion seems to do nothing.**
On Blender 4.1 and earlier it drove `use_gtao`. EEVEE Next (4.2+) removed that
and folds occlusion into Fast GI; versions of this add-on before 1.2.0 only set
the old name, so the control was inert on Blender 5.0. Update, or use Cycles,
where occlusion is inherent.

**Hydrogens disappear on a white background.**
Pure-white atoms are automatically darkened to 0.90 luminance on light
backgrounds. If you overrode the palette, do the same by hand, or enable
**Outline**.

**Part of the molecule looks fragmented.**
Most often a group pointing at the camera: overlapping spheres seen end-on.
Rotate the view (Top or Isometric) to check. If geometry really is missing, the
clip planes are the next suspect — **Frame Camera** resets them to hug the
scene.

**The figure does not fill the frame.**
The frame is fitted to the projected extent for the chosen aspect ratio. A wide
flat molecule in a 4:3 frame leaves space above and below. Change the output
aspect ratio or the camera view.

**Legend text is cut off at the right edge.**
The camera reserves 17% of the width when a colour bar is drawn. If you framed
the camera manually afterwards, press **Frame Camera** again — it re-applies
the reservation.

**Transparent background renders black.**
Set **Background** to *Transparent* rather than making the world black; that
sets `film_transparent` and switches the output to RGBA.

---

## Performance

**Blender freezes while loading a cube.**
It should not — cube reads run on a worker thread. If it does, you are probably
in `--background` mode, where operators run synchronously by design.

**Building is slow.**
Use *Preview* while adjusting, reduce **Crop margin**, and lower **Default cube
grid**. A 100³ cube extracts in well under a second; a 200³ cube takes a few.

**The cache is huge.**
Cube files are large. **Purge Stale**, or **Clear Cache** for the project. The
cache never contains anything that cannot be regenerated.

---

## Reporting a problem

Include:

1. the **Log** contents from the Validation and Provenance panel,
2. `qcr_manifest.json` from the project's cache folder,
3. the ORCA and Multiwfn versions from Preferences,
4. `bpy.app.version_string`,
5. the failing command's output, which the error already shows verbatim.
