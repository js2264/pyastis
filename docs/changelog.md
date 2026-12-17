# Changelog

Every change a user can notice, by version, in
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/)'s format. Versions
follow [semantic versioning](https://semver.org).

## Unreleased

### Added

- `pyastis pipeline` writes the log of its run beside its outputs,
  `<sample>.pyastis_<YYYYMMDDHHMMSS>.log`: hicstuff's header (the version, the
  date, the command line and every parameter), then every message of the run.
- The report of a run: `pyastis pipeline` writes it at its end, and the new
  `pyastis report` writes it from what a run left. `<sample>.report.txt` holds
  its numbers, `<sample>.report_mqc.yaml` its row of MultiQC's General
  Statistics, and `<sample>.report.html` a page with the structures in 3D.
  jinja2 (3.1 or newer) and pyyaml (6.0.2 or newer) are new dependencies.
- `-v/--verbose` (debug messages) and `-q/--quiet` (warnings and errors only)
  on every command.
- The PDB files name the chromosome and the bins of each chain, in a
  `REMARK 4` line.
- Python 3.11 to 3.14 are supported: pyastis needs Python 3.10 or newer. On
  3.12 and newer it installs setuptools, since pastis imports `distutils`.
- The documentation site, <https://js2264.github.io/pyastis/>, with the
  command line's reference, the file formats and the Python API.

### Changed

- The commands' messages go through logging, to stderr, as `LEVEL :: message`,
  without the emojis; `-q` keeps warnings and errors. `view --script` still
  prints its PyMOL commands on stdout.
- `pyastis view` refuses a width, a height or a resolution below 1 as a usage
  error (exit code 2), where it printed an error and exited with 0.
- PyMOL is loaded by `pyastis view` alone, not by every command. On macOS with
  Python 3.10, where pymol-open-source's wheels cannot load their libraries,
  every command but `view` now works, and `view` says why it cannot.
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
