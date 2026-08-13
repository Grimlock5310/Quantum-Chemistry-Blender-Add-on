# Contributing

Thank you for considering a contribution to Quantum Chemistry Renderer.

## Development setup

1. Use Python 3.10 or newer with NumPy installed for the Blender-independent core tests.
2. Run `python run_tests.py` before submitting a change.
3. Run `python build_zip.py` and validate the resulting archive with Blender 4.2 or newer for changes that affect packaging or registration.
4. For Blender-facing changes, run the background smoke test described in the main README when suitable ORCA test data are available.

Do not commit proprietary ORCA or Multiwfn binaries, unpublished calculation folders, generated cube files, personal paths, credentials, or data that you do not have permission to redistribute.

Please keep scientific conventions explicit, preserve provenance recording, and add a regression test whenever a change could alter a numerical result or rendered interpretation.

By contributing, you agree that your contribution is licensed under GPL-3.0-or-later.

