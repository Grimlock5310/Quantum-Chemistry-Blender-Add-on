"""Quantum Chemistry Renderer -- publication figures from ORCA calculations.

Packaged as a Blender extension (``blender_manifest.toml``) for Blender 4.2+
and 5.x.  ``bl_info`` is kept for the legacy installer path so the same folder
can also be installed with *Install from Disk* on builds that still accept it.

The scientific core lives in :mod:`quantum_chem_renderer.qcr` and does not
import ``bpy``; the Blender integration lives in
:mod:`quantum_chem_renderer.blender`.
"""

from __future__ import annotations

bl_info = {
    "name": "Quantum Chemistry Renderer",
    "author": "Tyler Davis",
    "version": (1, 3, 0),
    "blender": (5, 0, 0),
    "location": "View3D > Sidebar > QC Renderer",
    "description": ("Publication-quality figures from ORCA and Multiwfn "
                    "results: orbitals, densities, ESP, Fukui functions, "
                    "TD-DFT spectra, QTAIM and NCI."),
    "doc_url": "https://github.com/Grimlock5310/Quantum-Chemistry-Renderer",
    "category": "Import-Export",
}

__version__ = "1.3.0"


def register() -> None:
    from .blender import register as _register
    _register()


def unregister() -> None:
    from .blender import unregister as _unregister
    _unregister()
