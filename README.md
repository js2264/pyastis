# pyastis

Python package for chromosome structure analysis.

## Installation

### From source

```bash
pip install -e .
```

### With development dependencies

```bash
pip install -e ".[dev]"
```

## Dependencies

- `cooler`: For working with Hi-C data
- `pastis`: Chromosome structure reconstruction (from https://github.com/hiclib/pastis)
- `pymo`: Molecular modeling utilities

## Usage

```bash
pyastis parse data/7E45DD.cool -o pre
pyastis run pre
```
