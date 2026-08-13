# Third-party software and scientific-method notices

Quantum Chemistry Renderer is licensed under GPL-3.0-or-later. The installable add-on contains its own Python source and uses NumPy supplied with Blender; it does not bundle the external programs listed below.

## Blender

The add-on targets Blender 4.2 or newer and uses Blender's Python API. Blender is distributed under the GNU General Public License. See <https://www.blender.org/about/license/>.

## ORCA

ORCA and its utilities (`orca_plot`, `orca_2aim`, `orca_2mkl`, and `orca_mapspc`) are separate software distributed by FACCTs under their own terms. They are not downloaded or redistributed by this repository. Users must obtain ORCA independently and cite the version and methods used in their calculations.

## Multiwfn

Multiwfn is separate software by Tian Lu and is not downloaded or redistributed here. Users must obtain it independently and cite the program and version used.

## VMD

VMD is an optional external cross-checking tool and is not bundled. Users must obtain it independently under its own terms.

## NumPy

The numerical core imports NumPy from Blender's bundled Python environment. No NumPy wheel or source distribution is included in the add-on archive.

## Marching cubes

The repository contains an independent NumPy implementation of the classic marching-cubes method and its canonical case table. The method should be attributed to Lorensen and Cline, “Marching Cubes: A High Resolution 3D Surface Construction Algorithm,” *Computer Graphics* 21(4), 1987, DOI: 10.1145/37402.37422.

## Scientific data

The public repository includes example rendered images but no ORCA calculation folders, wavefunctions, cube grids, or crystallographic source records. Contributors are responsible for confirming redistribution rights before adding scientific datasets.

