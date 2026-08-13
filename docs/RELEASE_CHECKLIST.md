# Release checklist

1. Update the version in `quantum_chem_renderer/__init__.py`, `quantum_chem_renderer/qcr/__init__.py`, `quantum_chem_renderer/blender/ops.py`, `quantum_chem_renderer/blender_manifest.toml`, and `CITATION.cff`.
2. Update `docs/CHANGELOG.md` and the verified-environment statement in `docs/STATUS.md`.
3. Run `python run_tests.py` and, when an authorized integration dataset is available, run the optional integration suite.
4. Run `python build_zip.py`.
5. Validate the ZIP with Blender: `blender --command extension validate dist/quantum_chem_renderer-<version>.zip`.
6. Run the background smoke test described in the main README.
7. Inspect the archive to confirm it contains only the `quantum_chem_renderer/` package and no caches, datasets, binaries, secrets, or personal paths.
8. Record the printed SHA-256 digest in the GitHub release notes and attach the ZIP as a release asset rather than committing it to Git history.
9. Tag the release as `v<version>` and create the corresponding GitHub release.

