# Quickstart

A first structure, from the test data in the repository: Hi-C of
*Saccharomyces cerevisiae*, chromosome XVI, at 16 kb.

```bash
git clone https://github.com/js2264/pyastis.git
cd pyastis
```

## In one command

```bash
pyastis pipeline data/7E45DD.mcool out -r 16000 -R chrXVI:1-600000 \
    --method poisson --seed 1 --annotations data/S288c_centromeres.bed
pyastis view out.poisson.pdb figure.png
```

`pipeline` reads the region from the `.mcool` file at 16 kb, normalizes it,
estimates a structure by multidimensional scaling, refines it with the Poisson
model, and writes both as PDB files: `out.mds.pdb` and `out.poisson.pdb`. The
centromere's bead is named `CEN` in them, after `data/S288c_centromeres.bed`.
`view` renders the refined one to `figure.png`, its telomeres in yellow and
its centromere in red.

The run also leaves its log, `out.pyastis_<YYYYMMDDHHMMSS>.log`, and its
report: `out.report.html`, a page with its numbers and its structures in 3D,
`out.report.txt`, the same numbers for scripts, and `out.report_mqc.yaml`, for
[MultiQC](https://multiqc.info) (`multiqc .` gathers the runs of a folder into
one table).

Without `--region`, it models the whole genome, which takes minutes rather
than seconds; with `--mds-only`, it stops at the MDS structure.

## Step by step

The same, one step at a time, keeping every file:

```bash
pyastis parse data/7E45DD.mcool -r 16000 -R chrXVI:1-600000 -o pre   # pre.matrix.txt, pre.bins.bed
pyastis model pre.matrix.txt pre.bins.bed out --method poisson --seed 1   # out.mds.txt, out.poisson.txt
pyastis convert out.poisson.txt pre.bins.bed out.poisson --annotations data/S288c_centromeres.bed   # out.poisson.pdb
pyastis view out.poisson.pdb figure.png
```

`--method negative_binomial`, the default, refines the structure with the
negative binomial model instead, into `out.nb.txt`. These commands write no
log; `pyastis report out` writes the run's report from its PDB files all the
same. The
[command line](cli.md) lists every option, and [file formats](formats.md) what
each file holds.
