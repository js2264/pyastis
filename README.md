<!-- ![Python Version from PEP 621 TOML](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Fjs2264%2Fpyastis%2Frefs%2Fheads%2Fdevel%2Fpyproject.toml)
[![PyPI - Version](https://img.shields.io/pypi/v/pyastis)](https://pypi.org/project/pyastis/)
[![Test & Doc](https://github.com/js2264/pyastis/actions/workflows/ci.yml/badge.svg)](https://github.com/js2264/pyastis/actions/workflows/ci.yml)
[![Codecov](https://img.shields.io/codecov/c/gh/js2264/pyastis)](https://app.codecov.io/gh/js2264/pyastis)
[![Black](https://img.shields.io/badge/style-black-black)](https://github.com/psf/black) -->

# pyastis

Python package for chromosome structure analysis.

## Installation

### With mamba + pip

```bash
micromamba create -n pyastis -y "python<3.11"
micromamba run -n pyastis pip install git+https://github.com/js2264/pyastis.git
```

## Usage

### Pipeline command

Activate your environment with `micromamba activate pyastis` or append `micromamba run -n pyastis` before each command (if using mamba to install `pyastis`). 

Complete workflow in a single command: 

```bash
# Whole genome
pyastis pipeline data/7E45DD.cool out --seed 1

# Specific resolution
pyastis pipeline data/7E45DD.mcool out --seed 1 -r 16000

# Specific region
pyastis pipeline data/7E45DD.mcool out --seed 1 -r 16000 -R chrXVI:1-600000 

# MDS-only (faster)
pyastis pipeline data/7E45DD.mcool out -r 16000 --mds-only

# Using Poisson modeling and annotating centromeres in the output PDB
pyastis pipeline data/7E45DD.mcool out --seed 1 -r 16000 -R chrXVI:1-600000 --method poisson --annotations data/S288c_centromeres.bed
```

### Individual commands

For more control, run steps separately:

```bash
# Whole genome modeled with Poisson
pyastis parse data/7E45DD.mcool -r 16000 -o pre
pyastis model pre.matrix.txt pre.bins.bed out --method poisson --seed 1
pyastis convert out.poisson.txt pre.bins.bed out.poisson --annotations data/S288c_centromeres.bed

# Whole genome modeled with Negative Binomial
pyastis model pre.matrix.txt pre.bins.bed out --method negative_binomial --seed 1
pyastis convert out.nb.txt pre.bins.bed out.nb --annotations data/S288c_centromeres.bed

# Specific loci 
pyastis parse data/7E45DD.mcool -R chrXVI:1-600000 -r 16000 -o pre
pyastis model pre.matrix.txt pre.bins.bed out --method poisson --seed 1
pyastis convert out.poisson.txt pre.bins.bed out.poisson
```

### Plotting the results

```bash
pyastis view out.poisson.pdb figure.poisson.png
pyastis view out.nb.pdb figure.nb.png
```
