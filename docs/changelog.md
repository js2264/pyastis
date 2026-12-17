# Changelog

Every change a user can notice, by version, in
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/)'s format. Versions
follow [semantic versioning](https://semver.org).

## Unreleased

### Added

- Python 3.11 to 3.14 are supported: pyastis needs Python 3.10 or newer. On
  3.12 and newer it installs setuptools, since pastis imports `distutils`.
- The documentation site, <https://js2264.github.io/pyastis/>, with the
  command line's reference, the file formats and the Python API.

### Changed

- Python 3.9 is no longer supported.
- Every dependency has a floor, the oldest version the tests pass with: numpy
  2.0 (which pymol-open-source requires), pandas 2.2.2, scipy 1.13, cooler
  0.10.3, pyranges 0.1.3, click 8.1.8, cloup 3.0 and iced 0.6.
- scipy is held below 1.18, which removed an argument that pastis passes.
- The package metadata declares its licence as `CC-BY-NC-4.0`, the licence of
  `LICENSE`; it named MIT by mistake.
- pyastis is built by hatchling, its version written once, in
  `pyproject.toml`. The `pyastis.version` module is gone: use
  `pyastis.__version__`.
- The development tools (tests, linters, docs) moved from the `test`, `docs`
  and `dev` extras to uv's dependency groups: `uv sync` installs them.

### Fixed

- `pyastis pipeline` with `--method negative_binomial`, the default, wrote the
  MDS structure only: it now also writes the refined structure,
  `<prefix>.nb.pdb` and `<prefix>.nb.txt`, and keeps its coordinates with
  `--keep-intermediate`.
- `pyastis pipeline` names the method in its "Mode" line, which showed the
  `model` command's internal name.
- `pyastis convert` no longer suggests `pyastis visualize` and
  `pyastis view-info`, which do not exist.
