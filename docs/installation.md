# Installation

pyastis runs on Linux (x86-64) and macOS, with Python 3.10 or newer.

!!! note "Not on PyPI yet"

    pyastis needs [pastis](https://github.com/hiclib/pastis) 0.5.0, which is
    not on PyPI yet: pyastis installs it from its repository, which PyPI does
    not allow a package to do. Until pastis 0.5.0 is published, pyastis is
    installed from GitHub, with [git](https://git-scm.com) on the `PATH`.

=== "pip"

    ```bash
    pip install git+https://github.com/js2264/pyastis.git
    ```

=== "uv"

    ```bash
    uv tool install git+https://github.com/js2264/pyastis.git   # the command
    uv add git+https://github.com/js2264/pyastis.git            # a project's dependency
    ```

`pyastis --version` says which version is installed.

## What it needs

- **A C compiler.** [iced](https://github.com/hiclib/iced), which normalizes
  the contact maps, is published as source only, so pip builds it as it installs
  it.
- **PyMOL**, which `pyastis view` renders with, comes from PyPI as
  `pymol-open-source`. It has wheels for Linux on x86-64 (glibc 2.35 or newer,
  as on Ubuntu 22.04) and for macOS, but none for Linux on arm64. On macOS,
  its wheels for Python 3.10 cannot load their libraries: there, `view` says
  so and stops, and every other command works. Use Python 3.11 or newer to
  render images on macOS.
- **On Python 3.12 and newer,** pyastis also installs setuptools, since pastis
  imports `distutils`, which Python 3.12 removed, and it holds scipy below
  1.18, since pastis calls an argument of scipy that 1.18 removed.
