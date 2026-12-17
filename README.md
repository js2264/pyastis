# pyastis

<!-- The PyPI and Python versions badges come with the first release on PyPI (docs/installation.md says why it waits). -->
[![CI](https://github.com/js2264/pyastis/actions/workflows/ci.yml/badge.svg)](https://github.com/js2264/pyastis/actions/workflows/ci.yml)
[![Docs](https://github.com/js2264/pyastis/actions/workflows/docs.yml/badge.svg)](https://js2264.github.io/pyastis/)
[![Codecov](https://codecov.io/gh/js2264/pyastis/branch/main/graph/badge.svg)](https://codecov.io/gh/js2264/pyastis)
[![License](https://img.shields.io/badge/license-CC--BY--NC--4.0-lightgrey)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

Generate 3D chromosome structures from Hi-C contact maps with the
[PASTIS](https://github.com/hiclib/pastis) algorithm: from a `.cool` or
`.mcool` file to PDB files and images, in one command.

## Install

```bash
pip install git+https://github.com/js2264/pyastis.git
```

pyastis is not on PyPI yet: it needs pastis 0.5.0, which is not either
([installation](https://js2264.github.io/pyastis/installation/)).

## Quick start

From a clone of this repository, which holds the test data:

```bash
pyastis pipeline data/7E45DD.mcool out -r 16000 -R chrXVI:1-600000 \
    --method poisson --seed 1 --annotations data/S288c_centromeres.bed
pyastis view out.poisson.pdb figure.png
```

The run leaves its structures as PDB files, its log, and its report:
`out.report.html`, with the structures in 3D, and a row for
[MultiQC](https://multiqc.info).

## Documentation

<https://js2264.github.io/pyastis/>: [installation](https://js2264.github.io/pyastis/installation/),
[quick start](https://js2264.github.io/pyastis/quickstart/), [the command line](https://js2264.github.io/pyastis/cli/)
and [how to cite pyastis](https://js2264.github.io/pyastis/citation/).
