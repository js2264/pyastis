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

## Commands

The four steps from a contact map to a picture are `parse`, `model`, `convert`
and `view`. `pipeline` runs the first three in one go.

```mermaid
flowchart LR
  cool[".cool / .mcool"] -- parse --> matrix[".matrix.txt<br>.bins.bed"]
  matrix -- model --> xyz[".mds.txt<br>.nb.txt or .poisson.txt"]
  xyz -- convert --> pdb[".pdb"]
  pdb -- view --> png[".png"]
```

### `pipeline` { #pipeline }

`pyastis pipeline COOL_FILE OUTPUT_PREFIX`: parses a `.cool` or `.mcool` file,
models its 3D structure, and writes it as PDB files, in one command. The
intermediate files go in a temporary directory, unless `--keep-intermediate`.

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
| `-q, --quiet` | off | No progress messages. |

It writes `<prefix>.mds.pdb` and `<prefix>.mds.txt`, from the MDS structure,
and, unless `--mds-only`, `<prefix>.nb.pdb` and `<prefix>.nb.txt` (negative
binomial) or `<prefix>.poisson.pdb` and `<prefix>.poisson.txt`, from the refined
one. These `.txt` files are the beads' tables, as `convert` writes them (see
[File formats](formats.md#the-beads-table)). With `--keep-intermediate`, the
coordinates that `model` wrote are copied to the same two names, over the
beads' tables.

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
| `-q, --quiet` | off | No progress messages. |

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
| `-q, --quiet` | off | No progress messages. |

It writes `<prefix>.pdb` and `<prefix>.txt`, the beads' table.

```bash
pyastis convert out.poisson.txt pre.bins.bed out.poisson --annotations data/S288c_centromeres.bed
```

### `view` { #view }

`pyastis view PDB_FILE OUTPUT_FILE`: renders a PDB file to a PNG image with
PyMOL, the telomeres in yellow and the centromeres in red.

| Option | Default | Description |
|---|---|---|
| `--chain-colors TEXT` | — | A chain's colour, `chain:colour` (`A:red`), a PyMOL colour name. Repeat it for several chains. |
| `--width INTEGER` | 2400 | The image's width, in pixels. |
| `--height INTEGER` | 1600 | The image's height, in pixels. |
| `--dpi INTEGER` | 300 | The image's resolution, in dots per inch. |
| `-v, --verbose` | off | Every step, as it goes. |
| `--script` | off | Print the PyMOL commands that render the structure, to paste in PyMOL's window, and render nothing. |

```bash
pyastis view out.poisson.pdb figure.png
pyastis view out.poisson.pdb figure.png --chain-colors A:red --chain-colors B:blue
```
