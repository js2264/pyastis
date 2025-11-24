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
pyastis pipeline data/7E45DD.mcool out -R chrXVI:1-600000 -r 16000 --seed 1 --mds-only --annotation-bed data/S288c_centromeres.bed
```

### Individual commands

For more control, run steps separately:

```bash
# Whole genome
pyastis parse data/7E45DD.mcool -r 16000 -o pre
pyastis model pre.matrix.txt pre.bins.bed out --seed 1
pyastis convert out.nb.txt pre.bins.bed out.nb.pdb

# Specific loci 
pyastis parse data/7E45DD.mcool -R chrXVI:1-600000 -r 2000 -o pre
pyastis model pre.matrix.txt pre.bins.bed out --seed 1
pyastis convert out.nb.txt pre.bins.bed out.nb.pdb
```
