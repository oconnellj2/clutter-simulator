# Changelog

## 2.0.0 (not released)

Changes since [lpl-tapir/simc](https://github.com/lpl-tapir/simc) at `f061413`. Config files still work, but their
results can change where this list says so.

### Added

- `simc run`, `fetch`, `validate` and `cache`. Inputs come from the PDS, with checksums and a local cache.
- Work runs on all CPU cores. The `-p` progress bar that the README promised works.
- `demInterp = cells`, which draws straight lines between terrain pixels. `sharad_fpb.ini` now uses it.
- Tests against the original and the PDS, CI, pre-commit hooks, a lock file and a Nix flake.

### Fixed

- **Mars echoes were about 34 samples (190 m) early**, because MOLA heights were read against 3,396,190 m instead
  of 3,396,000 m. The terrain file's own ellipsoid is used now.
- Latitudes and heights in the Mars tables are on the IAU 2000 ellipsoid, as their header says. They were on a sphere.
- Terrain was cut too tightly, which lost facets at the edges.
- Nadir positions had latitude and longitude swapped on terrain in EPSG:4326.
- `demInterp = True` ran out of memory on terrain in degrees.
- `exportFacetsArrayH5` wrote zeros. It now writes the facets, one column at a time, to save memory.
- `echomap.tif` counted only one facet per pixel and column.
- Config files could run Python code through `navfunc`. Only the listed readers are accepted now.
- simc crashed with current versions of its dependencies.

### Removed

- `batch/` and `example/` scripts with paths on lab computers, the `fetch/` scripts that `simc fetch` replaces, and
  `config/sharad_hrsc_roberto.ini`. All are in the git history.
- The settings `centerPlane` and `red`, which had no effect. They are ignored.
- The areoid raster for SHARAD. The PDS track file holds the same radius.
