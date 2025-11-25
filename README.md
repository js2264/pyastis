<!-- ![Python Version from PEP 621 TOML](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Fjs2264%2Fpyastis%2Frefs%2Fheads%2Fdevel%2Fpyproject.toml)
[![PyPI - Version](https://img.shields.io/pypi/v/pyastis)](https://pypi.org/project/pyastis/)
[![Test & Doc](https://github.com/js2264/pyastis/actions/workflows/ci.yml/badge.svg)](https://github.com/js2264/pyastis/actions/workflows/ci.yml)
[![Codecov](https://img.shields.io/codecov/c/gh/js2264/pyastis)](https://app.codecov.io/gh/js2264/pyastis)
[![Black](https://img.shields.io/badge/style-black-black)](https://github.com/psf/black) -->

# pyastis

Python package for chromosome structure analysis.

## Installation

### From GitHub

```bash
pip install git+https://github.com/js2264/pyastis.git
```

### From GitHub (development version)

```bash
pip install git+https://github.com/js2264/pyastis.git[dev]
```

### From local source with dev dependencies

```bash
pip install -e ".[dev]"
```

## Dependencies

- `cooler`: For working with Hi-C data
- `pastis`: Chromosome structure reconstruction (from https://github.com/hiclib/pastis)
- `pymo`: Molecular modeling utilities

## Usage

### Pipeline command (recommended)

Complete workflow in a single command:

```bash
# Whole genome
pyastis pipeline data/7E45DD.mcool out -r 16000 --seed 1

# Specific region
pyastis pipeline data/7E45DD.mcool out -R chrXVI:1-600000 -r 2000 --seed 1

# MDS-only (faster)
pyastis pipeline data/7E45DD.mcool out -r 16000 --mds-only

# With annotations
pyastis pipeline data/7E45DD.mcool out -R chrXVI:1-600000 -r 16000 --method poisson --seed 1 --annotations data/S288c_centromeres.bed
```

### Individual commands

For more control, run steps separately:

```bash
# Whole genome
pyastis parse data/7E45DD.mcool -r 16000 -o pre
pyastis model pre.matrix.txt pre.bins.bed out --method poisson --seed 1
pyastis convert out.poisson.txt pre.bins.bed out.poisson --annotations data/S288c_centromeres.bed

pyastis model pre.matrix.txt pre.bins.bed out --method negative_binomial --seed 1
pyastis convert out.nb.txt pre.bins.bed out.nb

# Specific loci 
pyastis parse data/7E45DD.mcool -R chrXVI:1-600000 -r 16000 -o pre
pyastis model pre.matrix.txt pre.bins.bed out --method poisson --seed 1
pyastis convert out.poisson.txt pre.bins.bed out.poisson
```

