"""``qcr`` -- the chemistry core of the Quantum Chemistry Renderer add-on.

Nothing in this package imports ``bpy``.  That is deliberate: every parser,
grid operation, isosurface extraction and sign convention can therefore be
unit-tested with plain Python and validated against reference data outside
Blender, which is where scientific correctness has to be established.

The Blender-facing code lives in :mod:`quantum_chem_renderer.blender`.
"""

from __future__ import annotations

__all__ = [
    "cache", "colormaps", "cube", "discovery", "elements", "fukui",
    "geometry", "grids", "isosurface", "manifest", "multiwfn_out", "nci",
    "orca_out", "paths", "spectra", "svgplot", "tools", "units",
]

VERSION = (1, 3, 0)
VERSION_STRING = ".".join(str(v) for v in VERSION)
