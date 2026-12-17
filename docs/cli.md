# Command line

Every command of pyastis, and every option. `tests/test_docs.py`
checks this page against the command line: a command or an option that is
missing here, or that the command line does not have, fails the tests.

Each command has a section headed with its name, `` ### `name` { #name } ``
(`` #### `group name` `` for a command of a group),
with a table whose first column lists its options, short form first:
`` | `-o, --outdir` | … | ``. `-h, --help` and `--version` are left out.

`pyastis --version` prints the version, and `pyastis <command> --help` a
command's options.

## Conventions

Every command tells what it does on stderr, one line per message
(`INFO :: Writing bins to pre.bins.bed`), and takes these options:

| Option | Description |
|---|---|
| `-v, --verbose` | Debug messages too: the files written on the way, the details of each step. |
| `-q, --quiet` | Warnings and errors only: no progress messages. |

Only `pipeline` writes a log file, beside its outputs; the other commands
write none (see [Logs](formats.md#logs)). Exit codes are 0 for success, 1 for
an error and 2 for a wrong command line.

## Commands

The four steps from a contact map to a picture are `parse`, `model`, `convert`
and `view`. `pipeline` runs the first three in one go, and writes its log and
its report; `report` writes the report of a run again.

```mermaid
flowchart LR
  cool[".cool / .mcool"] -- parse --> matrix[".matrix.txt<br>.bins.bed"]
  matrix -- model --> xyz[".mds.txt<br>.nb.txt or .poisson.txt"]
  xyz -- convert --> pdb[".pdb"]
  pdb -- view --> png[".png"]
```

### `pipeline` { #pipeline }

`pyastis pipeline COOL_FILE OUTPUT_PREFIX`: parses a `.cool` or `.mcool` file,
models its 3D structure, and writes it as PDB files, in one command, then the
report of the run. The intermediate files go in a temporary directory, unless
`--keep-intermediate`. The run's sample is the prefix's name: `results/S1` is
the sample `S1`, whose files go in `results/`.

| Option | Default | Description |
|---|---|---|
| `-r, --resolution INTEGER` | — | The resolution to read from a multi-resolution `.mcool` file. Without it, the file is read as it is. |
| `-R, --region TEXT` | — | The region to model, `chr:start-end` (`chrI:10000-50000`). Without it, the whole genome. |
| `-p, --percentage-to-filter FLOAT` | 0.02 | The fraction of bins with the fewest contacts to filter out before normalization. |
| `-a, --alpha FLOAT` | -3 | The model's alpha parameter (counts against distance). |
| `-b, --beta FLOAT` | 1 | The model's beta parameter (the scaling factor). |
| `-i, --max-ice-iter INTEGER` | 300 | The most iterations of ICE normalization. |
| `-s, --seed INTEGER` | 0 | The random seed, for reproducible structures. |
| `--method [poisson\|negative_binomial]` | negative_binomial | The statistical model that refines the MDS structure. |
| `-m, --mds-only` | off | The MDS structure only, without refinement: faster, less accurate. |
| `--annotations FILE` | — | A BED file whose features name the beads they overlap in the PDB files (centromeres, for instance). |
| `-k, --keep-intermediate` | off | Keep the intermediate files: `<prefix>.matrix.txt`, `<prefix>.bins.bed` and the coordinates (`<prefix>.mds.txt`, …). |
| `-v, --verbose` | off | Debug messages too, on stderr and in the log file. |
| `-q, --quiet` | off | Warnings and errors only on stderr; the log file keeps every message. |

It writes `<prefix>.mds.pdb` and `<prefix>.mds.txt`, from the MDS structure,
and, unless `--mds-only`, `<prefix>.nb.pdb` and `<prefix>.nb.txt` (negative
binomial) or `<prefix>.poisson.pdb` and `<prefix>.poisson.txt`, from the refined
one. These `.txt` files are the beads' tables, as `convert` writes them (see
[File formats](formats.md#the-beads-table)). With `--keep-intermediate`, the
coordinates that `model` wrote are copied to the same two names, over the
beads' tables.

Then, beside them:

- the report of the run, as [`report`](#report) writes it:
  `<sample>.report.txt`, `<sample>.report_mqc.yaml` and `<sample>.report.html`;
- its log, `<sample>.pyastis_<YYYYMMDDHHMMSS>.log`, timed when the run started
  (see [Logs](formats.md#logs)).

```bash
# Chromosome XVI of the test data, at 16 kb, modelled with the Poisson model,
# its centromere named in the PDB file
pyastis pipeline data/7E45DD.mcool out -r 16000 -R chrXVI:1-600000 \
    --method poisson --seed 1 --annotations data/S288c_centromeres.bed
```

### `parse` { #parse }

`pyastis parse COOL_FILE`: reads a contact map from a `.cool` or `.mcool` file
and writes its raw counts as a dense matrix, with its bins.

| Option | Default | Description |
|---|---|---|
| `-r, --resolution INTEGER` | — | The resolution to read from a multi-resolution `.mcool` file. Without it, the file is read as it is. |
| `-o, --output-prefix TEXT` | the input's name | The prefix of the files it writes. |
| `-R, --region TEXT` | — | The region to read, `chr:start-end` (`chrI:10000-50000`). Without it, the whole genome. |

It writes `<prefix>.matrix.txt` and `<prefix>.bins.bed`.

```bash
pyastis parse data/7E45DD.mcool -r 16000 -o pre
```

### `model` { #model }

`pyastis model MATRIX_FILE BED_FILE OUTPUT_PREFIX`: filters and normalizes the
contact matrix (ICE), estimates a structure by multidimensional scaling (MDS),
then refines it with a Poisson or a negative binomial model.

| Option | Default | Description |
|---|---|---|
| `-p, --percentage-to-filter FLOAT` | 0.02 | The fraction of bins with the fewest contacts to filter out before normalization. |
| `-a, --alpha FLOAT` | -3 | The model's alpha parameter (counts against distance). |
| `-b, --beta FLOAT` | 1 | The model's beta parameter (the scaling factor). |
| `-i, --max-ice-iter INTEGER` | 300 | The most iterations of ICE normalization. |
| `-s, --seed INTEGER` | 0 | The random seed, for reproducible structures. |
| `--method [poisson\|negative_binomial]` | negative_binomial | The statistical model that refines the MDS structure. |
| `-m, --mds-only` | off | The MDS structure only, without refinement: faster, less accurate. |
| `-v, --verbose` | off | Debug messages too. |
| `-q, --quiet` | off | Warnings and errors only. |

It writes `<prefix>.mds.txt` and, unless `--mds-only`, `<prefix>.nb.txt`
(negative binomial) or `<prefix>.poisson.txt`: one bead per line, its x, y and
z. The beads of bins filtered out are `nan`.

```bash
pyastis model pre.matrix.txt pre.bins.bed out --method poisson --seed 1
```

### `convert` { #convert }

`pyastis convert COORDINATES_FILE BED_FILE OUTPUT_PREFIX`: writes a structure
as a PDB file, one chain per chromosome, the beads of each chromosome
connected in order.

| Option | Default | Description |
|---|---|---|
| `-a, --annotations FILE` | — | A BED file whose features name the beads they overlap (centromeres, for instance). |
| `-v, --verbose` | off | Debug messages too. |
| `-q, --quiet` | off | Warnings and errors only. |

It writes `<prefix>.pdb` and `<prefix>.txt`, the beads' table.

```bash
pyastis convert out.poisson.txt pre.bins.bed out.poisson --annotations data/S288c_centromeres.bed
```

### `view` { #view }

`pyastis view PDB_FILE OUTPUT_FILE`: renders a PDB file to a PNG image with
PyMOL, the telomeres in yellow and the centromeres in red. It is the only
command that loads PyMOL, which cannot be loaded on macOS with Python 3.10
(see [Installation](installation.md#what-it-needs)).

| Option | Default | Description |
|---|---|---|
| `--chain-colors TEXT` | — | A chain's colour, `chain:colour` (`A:red`), a PyMOL colour name. Repeat it for several chains. |
| `--width INTEGER` | 2400 | The image's width, in pixels, 1 or more. |
| `--height INTEGER` | 1600 | The image's height, in pixels, 1 or more. |
| `--dpi INTEGER` | 300 | The image's resolution, in dots per inch, 1 or more. |
| `-v, --verbose` | off | Every step of the rendering, as it goes, and debug messages. |
| `--script` | off | Print the PyMOL commands that render the structure, to paste in PyMOL's window, and render nothing. |

```bash
pyastis view out.poisson.pdb figure.png
pyastis view out.poisson.pdb figure.png --chain-colors A:red --chain-colors B:blue
```

### `report` { #report }

`pyastis report OUTPUT_PREFIX`: writes the report of a run from what it left
beside its output prefix, and never runs the analysis again: its structures
(`<prefix>.mds.pdb`, and `<prefix>.nb.pdb` or `<prefix>.poisson.pdb`) and its
log, if any. `pipeline` writes the same report at its end; `report` writes it
again, or writes one for a run made with `parse`, `model` and `convert`, whose
report then misses what only a log says (the run's parameters, the contacts,
the filtered bins).

| Option | Default | Description |
|---|---|---|
| `--force` | off | Replace the report of an earlier run of the prefix, which `report` otherwise refuses to overwrite. |

It writes, beside the structures, named after the sample:
`<sample>.report.txt`, every number of the report;
`<sample>.report_mqc.yaml`, the sample's row of [MultiQC](https://multiqc.info)'s
General Statistics table; and `<sample>.report.html`, a page with the
structures in 3D (see [the report of a run](formats.md#the-report-of-a-run)).

```bash
pyastis report out --force
multiqc .     # one row per run, from their report_mqc.yaml
```
