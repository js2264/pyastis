# File formats

What pyastis reads and writes, command by command (see the
[command line](cli.md)). Every text file is tab-separated, unless it says
otherwise.

## What it reads

### Contact maps

`parse` and `pipeline` read a contact map from a [cooler](https://cooler.readthedocs.io)
file: a `.cool` file, or one resolution of a multi-resolution `.mcool` file,
chosen with `--resolution`. They read the raw counts, not the balanced ones:
`model` normalizes them itself (ICE). `--region chr:start-end` reads one
region, as cooler fetches it.

### Annotations

`convert --annotations` and `pipeline --annotations` read a BED file of
features, such as centromeres (`data/S288c_centromeres.bed`): the chromosome,
the start and the end, then, optionally, the feature's name. A bead that
overlaps a feature takes, as its residue name in the PDB file, the first three
letters of the name, in capitals: `centro` gives `CEN`. A feature without a name
is named after its position.

## What it writes

### `<prefix>.bins.bed` { #binsbed }

The bins of the contact map, one per line, in the matrix's order: the
chromosome, the start and the end, without a header.

### `<prefix>.matrix.txt` { #matrixtxt }

The raw contact counts, as a dense square matrix: one line per bin, one column
per bin, without a header. A region of *n* bins writes *n* × *n* numbers, so a
whole genome at a high resolution makes a large file.

### The coordinates: `<prefix>.mds.txt`, `<prefix>.nb.txt`, `<prefix>.poisson.txt` { #coordinates }

What `model` writes: one line per bin, its bead's x, y and z, separated by
spaces (NumPy's `savetxt`). `.mds.txt` is the structure estimated by
multidimensional scaling; `.nb.txt` (negative binomial) and `.poisson.txt`
are that structure refined by the statistical model. The coordinates have no
unit. The beads of bins filtered out before normalization are `nan`, in the
refined structures.

### `<prefix>.pdb` { #pdb }

The structure, as a [PDB](https://www.wwpdb.org/documentation/file-format) file
that molecular viewers (PyMOL, ChimeraX) open:

- one `ATOM` record per bead, named `CA`, in bin order. Beads without
  coordinates (`nan`, or any coordinate beyond ±999) are left out;
- one chain per chromosome, `A`, `B`, … in the order of the bins;
- the residue's name says what the bead is: `TEL` for the first and the last
  bead of each chromosome (its telomeres), the annotation's three letters
  (`CEN`) for a bead with one, and `BED` for every other;
- the residue's number is the bin's, counted from 1 across the whole file;
- `CONECT` records join consecutive beads of the same chromosome, so that
  viewers draw each chromosome as a chain.

### The beads' table: `<prefix>.txt` { #the-beads-table }

What `convert` writes beside the PDB file: one line per bin, with a header, and
these columns:

| Column | What it holds |
|---|---|
| `chr`, `start`, `stop` | The bin. |
| `is_telomere` | `True` for the first and the last bin of each chromosome. |
| `annotation` | The name of the feature the bin overlaps, empty for none (only with `--annotations`). |
| `has_coords` | `False` when the bead has no coordinates, and is not in the PDB file. |
| `res_name` | The bead's residue name in the PDB file: `TEL`, `BED`, or an annotation's three letters. |
| `chr_position` | The bin's rank in its chromosome, from 0. |
| `ID` | The bin's rank in the file, from 1. |

### Images

`view` writes a PNG image of a PDB file, rendered by PyMOL: the beads as sticks
in light grey, the telomeres as yellow spheres and the centromeres (`CEN`) as red
ones, on a white background.

## Logs

pyastis writes no log file: its commands print their progress on the
terminal, and `--quiet` silences them.
