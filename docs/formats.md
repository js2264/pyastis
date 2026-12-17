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
- one chain per chromosome, `A`, `B`, … in the order of the bins, which a
  `REMARK 4` line names, with the residue numbers of its bins:
  `REMARK   4 Chain A: chrXVI, bins 1-38`;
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

## The report of a run

`pipeline` writes the report of its run at its end, and `report` writes it
from what a run left (CONVENTIONS.md § 12): beside the run's structures, named
after its sample, the output prefix's name.

| File | What it holds |
|---|---|
| `<sample>.report.txt` | Every number of the report, for scripts. |
| `<sample>.report_mqc.yaml` | The sample's row of [MultiQC](https://multiqc.info)'s General Statistics table: `multiqc .` gathers the rows of every run into one table. |
| `<sample>.report.html` | A page to read the run with: the numbers, the structures in 3D, a table of the chromosomes, the run's parameters and command line, and links to its files. Its plots are drawn by plotly.js, which it loads from its CDN: offline, it keeps its numbers and tables. |

The numbers come from the run's PDB files and from its log (see
[Logs](#logs)): a run made without `pipeline` has no log, and its report has
`NA` for what only the log says.

### `<sample>.report.txt` { #reporttxt }

`[section]`, then a key and its value per line; `[table: name]`, then a header
and a row per line; `NA` when missing. `true` and `false` for yes and no.
Distances are in the structure's own units, which are arbitrary (PASTIS's).
Its format is version 1: a key, a column, a unit or a MultiQC column that
changes, or goes, raises it.

| Section | Key | Unit | MultiQC column |
|---|---|---|---|
| `report` | `format_version` | | |
| | `sample` | the prefix's name | the row's name |
| | `prefix` | the run's output prefix, as given | |
| | `log` | the log's file name, `NA` without one | |
| | `pyastis_version` | the version that wrote the report | |
| | `written` | when, `YYYY-MM-DDTHH:MM:SS` | |
| `run` | `input`, `resolution`, `region`, `method`, `mds_only`, `seed`, `alpha`, `beta`, `percentage_to_filter`, `max_ice_iter`, `annotations`, `keep_intermediate` | the pipeline's parameters, as its log's header gives them (see the [command line](cli.md#pipeline)) | |
| | `model` | the structure the run ended with: `mds`, `poisson` or `negative_binomial` | Model |
| | `started` | when the run started, as its log gives it | |
| `commands` | `pipeline` | the run's command line | |
| `contact_map` | `bins` | bins of the contact map, from the PDB files | Bins |
| | `chromosomes` | chromosomes, the chains of the PDB files | Chromosomes |
| | `contacts` | contacts between different bins, from the log | Contacts |
| | `filtered_bins` | bins left out of the model, those with the fewest contacts (`--percentage-to-filter`), from the log | |
| | `filtered_pct` | `filtered_bins` in % of `bins` | Filtered |
| `mds`, `refined` | `method` | `refined` only: `poisson` or `negative_binomial` | |
| | `beads` | beads with coordinates, in the structure's PDB file | |
| | `beads_without_coordinates` | bins without (`NA` when the PDB file does not say how many bins there are) | |
| | `telomeres` | beads named `TEL` | |
| | `annotated_beads` | beads named after an annotation (`CEN`…) | |
| | `radius_of_gyration` | the root mean square distance of the beads to their centre | |
| | `bead_distance_mean` | the mean distance between the beads of consecutive bins of a chromosome | |

The table `chromosomes` has a row per chromosome: `chromosome`, `chain`, `bins`,
and for each structure, `mds_beads` and `mds_radius_of_gyration`, then
`refined_beads` and `refined_radius_of_gyration`.

### `<sample>.report_mqc.yaml` { #report_mqcyaml }

MultiQC's custom content, `id: pyastis`: the sample's row of its General
Statistics table, with the columns above (Bins, Contacts, Filtered,
Chromosomes, Model). Every sample's file declares every column, so that
MultiQC merges the samples into one table.

## Logs

Only `pipeline` writes a log file (CONVENTIONS.md § 11): beside its outputs,
`<sample>.pyastis_<YYYYMMDDHHMMSS>.log`, timed when the run started, in local
time. The other commands write no log file: like `pipeline`, they log to
stderr, as `LEVEL :: message`.

The log starts with a header, as hicstuff's does: the version, the date, the
command line, then each parameter, as given or by default, and a line of
dashes.

```text
## pyastis: v0.1.0 log file
## date: 2026-12-17 11:31:50
## cmd: pyastis pipeline data/7E45DD.mcool out --resolution 16000 --region chrXVI:1-600000 --seed 1 --method poisson
## cool_file: data/7E45DD.mcool
## output_prefix: out
## resolution: 16000
…
---
```

Then one line per message, `YYYY-MM-DD,HH:MM:SS :: LEVEL :: message`: every
message at INFO and above, and at DEBUG too with `--verbose`; `--quiet` limits
stderr, never the file. The last line says what the run wrote and how long it
took (`Structures and report written after 0h 0m 9s: …`); a run that stops on
an error ends with the error instead.

`report` reads two lines of the log, which change only with a changelog entry:

- `Contact map: <bins> bins, <contacts> contacts between different bins`;
- `Filtered out: <filtered> of <bins> bins, with the fewest contacts`.
