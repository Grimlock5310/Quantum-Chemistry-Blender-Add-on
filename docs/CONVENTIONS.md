# Scientific conventions

Every quantity this add-on draws is defined here, with its units, its sign
convention and the colour that represents each sign. These strings are the same
ones the legends and the manifest use, so a figure, its caption and its
provenance record cannot disagree.

Unless stated otherwise: **lengths are angstrom**, **scalar fields are in
atomic units**, and **grids are converted to angstrom on read**.

---

## 1. Units and constants

| Quantity | Internal unit | Notes |
|---|---|---|
| Geometry | Å | cube files are converted from bohr on read |
| Grid axes and origin | Å | full 3×3 axis matrix, so skewed grids are exact |
| Orbital amplitude ψ(r) | bohr^(−3/2) | as written by `orca_plot` |
| Electron density ρ(r) | e·bohr^(−3) | |
| Electrostatic potential V(r) | hartree/e (a.u.) | displayable as eV or kcal·mol⁻¹·e⁻¹ |
| Orbital energies | eV (displayed), E_h (parsed) | |
| Excitation energies | eV, cm⁻¹, nm | |
| QTAIM ρ, ∇²ρ, H(r) | a.u. | taken verbatim from Multiwfn |
| sign(λ₂)ρ | a.u. | |

Constants are CODATA 2018: `BOHR_TO_ANG = 0.529177210903`,
`HARTREE_TO_EV = 27.211386245988`.

**Cube units.** The sign of the voxel counts on lines 4–6 selects the unit:
positive means bohr, negative means angstrom. Both are handled, per axis. A
regression test writes the same field in both conventions and asserts the
parsed geometry is identical — the failure mode being a doubled or missing
conversion, which produces a molecule 1.89× too large.

---

## 2. Molecular orbitals

A cube from `orca_plot` holds ψ(r), which is **signed**. Two isosurfaces are
drawn:

```
positive lobe :  ψ(r) = +isovalue
negative lobe :  ψ(r) = −isovalue
```

Default isovalue **0.03 a.u.** — the usual choice for valence orbitals of
organic and coordination compounds. 0.02 shows more diffuse character, 0.05
shows only the core of each lobe.

> The overall sign of an MO is arbitrary — it is fixed by the SCF, not by
> physics. Only the *relative* phase between lobes is meaningful. Colours
> therefore mean "opposite phases", never "positive is better".

Phase colour pairs:

| Preset | Positive / negative | Note |
|---|---|---|
| `classic` | red / blue | the most common convention |
| `orange_green` | orange / green | Chemcraft and GaussView default |
| `green_orange` | green / orange | the same pair, swapped |
| `blue_orange` | blue / orange | colourblind-safe |
| `purple_green` | purple / green | colourblind-safe |
| `teal_magenta` | blue / magenta | colourblind-safe |

Red/green and orange/green are **not** colourblind-safe. They are offered
because they are what readers expect, and the UI says so. The chosen pair is
recorded in the manifest.

### Frontier orbital identification

HOMO and LUMO are read from the **occupation column** of `ORBITAL ENERGIES`,
never computed as N/2. This is the only approach that is correct with

* **effective core potentials** — for the test complex ORCA reports 352
  electrons (not 380) because the def2 ECP on Pd removes 28 core electrons, so
  HOMO = 175, not 189;
* fractional occupations;
* unrestricted references, where α and β have separate HOMOs.

Generated cubes are verified against the request: the comment line
`Molecular orbital 175 of operator 0` must name the orbital that was asked
for, otherwise the cube is rejected rather than rendered.

---

## 3. Electron and spin density

```
electron density  rho(r)            >= 0 everywhere
spin density      rho_alpha - rho_beta   signed
```

The electron density is drawn as a **single** surface — a "negative lobe" of a
non-negative quantity would always be empty, and a two-colour legend for it
would be misleading. Default isovalue **0.02 a.u.** for a shape-revealing
surface; **0.002 a.u.** for the molecular surface used in MEP maps.

Spin density is drawn as a signed pair: positive = excess α, negative =
excess β.

---

## 4. MEP / ESP surface

The figure is an **isosurface of the electron density coloured by the
electrostatic potential sampled on it**:

1. extract ρ(r) = 0.002 a.u. (adjustable),
2. evaluate V(r) at each surface vertex by trilinear interpolation,
3. map V to colour with a diverging map and a stated range.

```
negative V  (blue)  electron-rich; attracts an electrophile or a proton
positive V  (red)   electron-poor; attracts a nucleophile
```

Default map `bwr_esp` (blue–white–red), the ORCA/GaussView convention readers
expect. `coolwarm_cb` is the colourblind-safe alternative.

> **This is not an ESP isosurface.** A surface of constant V is a different
> object and is frequently mislabelled as an MEP map. The add-on only ever
> builds the density surface and samples V on it; a test asserts that the
> sampled values *vary* across the surface, which a constant-V isosurface
> could not.

The colour range defaults to a robust symmetric percentile of the ESP values
**that actually occur on the surface** — not of the whole grid, which is
dominated by nuclear-cusp values no reader will ever see. Lock the range to
compare a series.

If the density and ESP cubes are on different lattices, the ESP is resampled
onto the density lattice and the operation is recorded in the manifest. If the
boxes overlap by less than 25% the operation is refused.

---

## 5. Atomic charges

Supported schemes, parsed separately and never mixed: **Mulliken**,
**Löwdin**, **Hirshfeld**, **CHELPG**, **MBIS**, and Hirshfeld charges from
Multiwfn's `CDFT.txt`.

```
positive charge  (red)   electron-poor atom
negative charge  (blue)  electron-rich atom
```

> Charges from different partitioning schemes are **not comparable**. Mulliken
> values are strongly basis-set dependent; Löwdin and Hirshfeld are not on the
> same scale. The scheme name appears in the colour-bar label, in the caption
> and in the manifest, and the UI never offers a scheme that is absent from the
> output.

For the test complex the Pd charge is +0.22 (Mulliken), −1.01 (Löwdin) and
+0.45 (Hirshfeld) — three different signs of story from one wavefunction,
which is exactly why the scheme has to be stated.

Charge differences between two jobs are supported and are labelled as
differences.

---

## 6. Fukui functions and the dual descriptor

Finite-difference definitions at **frozen geometry**:

```
f+(r)  = rho_(N+1)(r) - rho_N(r)         nucleophilic attack
f-(r)  = rho_N(r)     - rho_(N-1)(r)     electrophilic attack
f0(r)  = [f+(r) + f-(r)] / 2             radical attack
Δf(r)  = f+(r) - f-(r)                   dual descriptor
       = rho_(N+1)(r) - 2 rho_N(r) + rho_(N-1)(r)
```

Condensed to atoms **from charges**, with the order reversed because a charge
*decrease* is an electron *gain*:

```
f_A+ = q_A(N)   - q_A(N+1)
f_A- = q_A(N-1) - q_A(N)
```

so that a **positive** value always means "this atom accumulates electron
density in that process". Exact condensed Fukui functions sum to 1; the sums
are computed and reported, and a deviation is a basis-set or partitioning
diagnostic, not something to hide.

```
Δf > 0  (red)   electrophilic region -> favours nucleophilic attack
Δf < 0  (blue)  nucleophilic region  -> favours electrophilic attack
```

Default volumetric isovalue **0.002 a.u.**

### Validation before any subtraction

`f±` is never computed until the three calculations are shown to describe the
same system. Checked, and refused if violated:

* atom count and **atom ordering** identical;
* geometry RMSD (warning above 0.02 Å, refusal above 0.5 Å) — the definitions
  assume a frozen geometry;
* electron counts exactly N+1 and N−1;
* total charges exactly q−1 and q+1;
* multiplicity changes by exactly 1 (warning otherwise);
* all three terminated normally;
* level of theory and basis set identical (warning if not — Fukui functions
  from mixed methods are meaningless).

Grids that differ are resampled onto the reference lattice by trilinear
interpolation, and the resampling record (shapes, origins, fraction of voxels
outside the source) goes into the manifest. Incompatible arrays are never
silently subtracted.

---

## 7. TD-DFT spectra

Transitions are read from ORCA's electric-dipole absorption table. Both
layouts are supported: ORCA 6's `Transition … fosc(D2)` and ORCA ≤5's
`State Energy Wavelength fosc`.

Broadening is applied on a **linear energy grid** (cm⁻¹ by default), because
broadening in wavelength is not equivalent and produces asymmetric bands. The
wavelength plot is the energy grid relabelled — which is what `orca_mapspc`
also does.

Both line shapes are **area-normalised to the same integrated intensity**:

```
integral eps(nu) d(nu) = 2.3148e8 * f      [L mol^-1 cm^-2, nu in cm^-1]
```

the inverse of the familiar `f = 4.32e-9 · ∫ε dν̃`. Switching between Gaussian
and Lorentzian therefore changes the band shape but not the oscillator-strength
content. `ε` is in L·mol⁻¹·cm⁻¹.

The band width is entered as **FWHM** (cm⁻¹ or eV) and converted internally;
a test verifies that the rendered band's measured FWHM equals the requested
one to within 1%.

Any rigid energy shift is stored in the spectrum settings and written to the
CSV header and the manifest, so a shifted spectrum can never be mistaken for a
raw one.

---

## 8. Excited-state densities

```
difference density   rho_excited(r) - rho_ground(r)
   positive (red)    density gained on excitation  (electron / attachment)
   negative (blue)   density lost on excitation    (hole / detachment)
```

NTO pairs are presented with their weights and the state label. Cubes come
from `orca_plot`'s CIS/TD-DFT menus or from ready-made files; the add-on does
not reconstruct transition densities itself.

---

## 9. QTAIM

Critical points, their Hessian eigenvalues and any traced gradient paths come
from **Multiwfn** (or AIMAll-compatible output). Nothing is searched for or
integrated inside Blender.

| Type | Meaning | Default symbol/colour |
|---|---|---|
| (3,−3) | nuclear attractor | sphere, grey |
| (3,−1) | bond critical point | sphere, red |
| (3,+1) | ring critical point | cube, blue |
| (3,+3) | cage critical point | octahedron, green |

Distinct **shapes** as well as colours, so the figure survives greyscale
printing.

Interaction character follows the standard Bader / Cremer–Kraka criteria:

```
∇²ρ < 0                    shared (covalent)
∇²ρ > 0 and H(r) < 0       intermediate / partially covalent
∇²ρ > 0 and H(r) > 0       closed shell (ionic, hydrogen bond, van der Waals)
```

### Poincaré–Hopf check

```
n(3,−3) − n(3,−1) + n(3,+1) − n(3,+3) = 1
```

for an isolated molecule. The sum is computed, shown in the caption when it
fails, and recorded as a failed validation in the manifest. The test complex
gives 87 − 99 + 14 − 0 = **2**, meaning the CP search (nuclei + atom-pair
midpoints only) missed points; re-running with triangle- and pyramid-centre
searches is the fix.

### Bond paths

Two sources, never conflated:

* **traced** — real gradient paths exported by Multiwfn;
* **proxy** — a quadratic Bézier through the bond critical point, drawn only
  when no traced paths exist and only if enabled. It reproduces the shape of an
  ordinary bond path closely but **is not a traced path**. The object carries
  `qcr_paths_traced = False`, the legend says "Bond-path proxy (not traced)",
  and the manifest records it.

BCPs are attached to their two nearest nuclei — the standard geometric
heuristic, recorded as such. An integration test asserts that a BCP lies
between the atoms it was assigned to.

---

## 10. NCI / RDG

An isosurface of the **reduced density gradient**

```
s(r) = |∇ρ| / (2 (3π²)^(1/3) ρ^(4/3))
```

coloured by **sign(λ₂)ρ**, where λ₂ is the middle eigenvalue of the density
Hessian.

```
sign(λ₂)ρ < 0  (blue)   attractive: hydrogen bond, halogen bond
sign(λ₂)ρ ≈ 0  (pale)   weak van der Waals / dispersion
sign(λ₂)ρ > 0  (red)    repulsive: steric clash inside a ring or cage
```

Defaults: RDG isovalue **s = 0.5**, colour range **±0.035 a.u.**, density
cutoff **0.05 a.u.**

The density cutoff matters. Above it the RDG surface degenerates into the
covalent bonding region and is not an NCI feature, so it is suppressed by
raising s to a large value there — which makes the surface simply not form,
rather than leaving ragged open edges from hiding faces afterwards.

`nci_bgr` reproduces the NCIPLOT blue–green–red standard; `nci_cb` is the
colourblind-safe default. Both are documented in the legend.

Which of two cubes is the RDG and which the signed density is decided from the
**sign distribution** (RDG is non-negative; sign(λ₂)ρ is ~50% negative), not
from magnitude — at a nucleus sign(λ₂)ρ reaches several hundred a.u.

---

## 11. Bond perception

In order of decreasing trustworthiness:

1. **Mayer bond orders** from the ORCA output, when present. A bond exists if
   its order exceeds a threshold (default 0.15) *and* the distance is
   physically plausible.
2. **Element-aware distance rules**, with separate tolerances for main-group
   (1.20 × Σr_cov), metal (1.12 ×) and hydrogen (1.15 ×) contacts, a
   coordination-number cap on metals, and a rule that metals bond only to
   plausible donor atoms.

Bond-order styling:

| Mayer order (no metal) | Drawn as |
|---|---|
| < 0.55 | coordination (dashed) |
| 0.55 – 1.30 | single |
| 1.30 – 1.70 | aromatic |
| 1.70 – 2.45 | double |
| > 2.45 | triple |

With a metal involved: below 0.75 → coordination (dashed), above → single.
Anything ambiguous is drawn as a plain line rather than asserting a bond order
the calculation does not support.

For the test complex this produces exactly the right picture: Pd–S (order
0.86) as solid bonds and Pd–O (order 0.43) as dashed dative bonds — a
distinction no distance criterion makes reliably.

Each hydrogen keeps only its single closest partner, and H–H is never drawn.

---

## 12. Colour and rendering conventions

* **View transform: Standard** by default. Filmic and AgX apply tone mapping
  that changes mapped colours, so an ESP or NCI colour bar would no longer
  match the surface. The UI warns when a non-standard transform is selected.
* **Orthographic camera** by default: no perspective distortion of bond
  lengths.
* Element colours follow the **Jmol/CPK** palette by default. Two alternatives
  are provided: `chemcraft` (near-black carbon, saturated heteroatoms, warm
  metals -- what most published figures use) and `dark_background`. Each is a
  set of per-element *overrides*; unlisted elements keep their Jmol colour, so
  reader expectations are never broken wholesale.
* A background-aware contrast adjustment then applies: on a white page
  pure-white hydrogen is darkened to 0.90 luminance so it does not disappear;
  on a dark background near-black atoms are lifted. Only the extremes are
  touched, and this affects display only -- never a mapped scientific value.
* **Colour space.** Every colour in this add-on -- element palettes, colour
  maps, phase pairs -- is authored as an **sRGB** hex value, and is converted
  to linear exactly once, where it enters Blender (material Base Color and
  `FLOAT_COLOR` vertex attributes, both of which are linear). SVG exports keep
  the sRGB values, which is what SVG expects. A colour bar and the surface it
  describes therefore always agree, and a `#1A1A1A` carbon renders as
  `#1A1A1A` rather than as a mid grey.
* **Shading is presentation, never data.** Material style, roughness,
  brightness clamp, lighting contrast, ambient occlusion and outlines change
  how a surface is lit, not what it represents. No mapped scientific value is
  altered by any of them, and all are recorded in the manifest.
* Diverging maps are always symmetric about zero unless explicitly unlocked.
* Every colour bar states its units and what each end means physically.
* Locking a colour range or an isovalue across a series is what makes the
  series comparable, and both locks are recorded in the manifest.

---

## 13. What is deliberately *not* done

* No topology analysis, NCI evaluation or wavefunction handling is
  reimplemented inside Blender. Established codes produce the numbers; Blender
  orchestrates and renders them.
* ORCA's binary `.gbw` is never parsed directly.
* No missing chemical result is estimated, interpolated or guessed. An
  unavailable figure says what is missing.
* Mesh smoothing is off by default; when enabled it moves vertices off the true
  isosurface and is recorded as such.
