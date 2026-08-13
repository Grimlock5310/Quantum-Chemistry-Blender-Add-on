# Public repository scope

The Git repository is intentionally narrower than the full local development folder.

## Included

- Blender extension source under `quantum_chem_renderer/`
- Blender-independent numerical and parser tests
- Build and smoke-test entry points
- User, configuration, conventions, troubleshooting, status, and release documentation
- Curated example renders under `gallery/`
- Licence, citation metadata, contribution guidance, and third-party notices
- A Windows GitHub Actions workflow for core tests and archive building

## Kept local and ignored

- `scripts_dev/`: workstation-specific development and gallery scripts containing local paths
- `gallery_mat/` and `gallery_style/`: experimental render comparisons
- `smoke_out/`: generated smoke-test images, tables, manifests, and `.blend` files
- `dist/`: generated installable ZIPs, which should be attached to GitHub Releases
- Python bytecode, editor state, caches, and temporary files
- ORCA/Multiwfn executables and all quantum-chemistry inputs or generated volumetric data

## Public-release checks

- No API tokens, passwords, private keys, or similar credentials were found.
- No personal Windows paths remain in the tracked candidate.
- No ORCA calculation folder, wavefunction, cube grid, or crystallographic source record is included.
- The repository is small enough for ordinary Git and has no file near GitHub's 100 MB per-file limit.

