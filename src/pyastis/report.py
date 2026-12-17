"""The report of a run (CONVENTIONS.md § 12), from what the run left beside its output prefix.

A run of ``pyastis pipeline OUTPUT_PREFIX`` leaves:

- its structures, as PDB files: ``<prefix>.mds.pdb``, and ``<prefix>.nb.pdb``
  or ``<prefix>.poisson.pdb`` unless it stopped at MDS. Their ``REMARK 4``
  lines name the chromosome and the bins of each chain;
- its log, ``<sample>.pyastis_<YYYYMMDDHHMMSS>.log``: its parameters (the
  header) and the size of its contact map (two lines, see pyastis.log).

:func:`collect` reads them, and never runs the analysis again: the structures
must be there, and the log is optional (a run made with ``parse``, ``model``
and ``convert`` has none, and its report then misses what only the log says).
:func:`write_report` writes, beside the prefix, named after the sample (the
prefix's name): ``<sample>.report.txt``, every number of the report, which
read_txt reads back; ``<sample>.report_mqc.yaml``, the sample's row of
MultiQC's General Statistics table; and ``<sample>.report.html``, a page with
the structures in 3D. ``docs/formats.md`` documents every key.

The writers are chromokit's report kit (pyastis._report, never edited here).
"""

from __future__ import annotations

import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import _report as kit
from .log import CONTACT_MAP_LINE, FILTERED_LINE
from .log import TOOL as LOG_TOOL
from .pastis3d import METHOD_SUFFIXES

logger = logging.getLogger(__name__)

#: The version of the format of report.txt and report_mqc.yaml: a key, a
#: column, a unit or a MultiQC column that changes, or goes, raises it; one
#: that comes does not.
FORMAT_VERSION = 1

#: The method of each refined structure's suffix: nb, negative_binomial.
METHOD_OF_SUFFIX = {suffix: method for method, suffix in METHOD_SUFFIXES.items()}

#: The columns of MultiQC's General Statistics table (report_mqc.yaml): the
#: key of report.txt, its section, and how MultiQC shows it. They are also
#: the cards of the page's overview.
MQC_COLUMNS = (
    (
        "bins",
        "contact_map",
        {"title": "Bins", "description": "Bins of the contact map that the run modelled", "format": "{:,.0f}"},
    ),
    (
        "contacts",
        "contact_map",
        {"title": "Contacts", "description": "Contacts between different bins of the contact map", "format": "{:,.0f}"},
    ),
    (
        "filtered_pct",
        "contact_map",
        {
            "title": "Filtered",
            "description": "Share of the bins left out of the model, those with the fewest contacts",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.1f}",
        },
    ),
    (
        "chromosomes",
        "contact_map",
        {"title": "Chromosomes", "description": "Chromosomes of the structure", "format": "{:,.0f}"},
    ),
    (
        "model",
        "run",
        {"title": "Model", "description": "The structure the run ended with: mds, poisson or negative_binomial"},
    ),
)

#: pyastis, as its reports name it (chromokit's report kit writes them).
TOOL = kit.Tool(
    name="pyastis",
    version=__version__,
    format_version=FORMAT_VERSION,
    columns=MQC_COLUMNS,
    id="pyastis",
    description="pyastis runs: the contact map and the 3D structure of each run",
    docs="https://js2264.github.io/pyastis/formats/#the-report-of-a-run",
    template=Path(__file__).resolve().parent / "templates" / "report.html.j2",
)

#: The parameters of the log's header that the report's run section keeps,
#: by their name in the header, and their key in report.txt.
RUN_KEYS = {
    "cool_file": "input",
    "resolution": "resolution",
    "region": "region",
    "method": "method",
    "mds-only": "mds_only",
    "seed": "seed",
    "alpha": "alpha",
    "beta": "beta",
    "percentage-to-filter": "percentage_to_filter",
    "max-ice-iter": "max_ice_iter",
    "annotations": "annotations",
    "keep-intermediate": "keep_intermediate",
}

#: The residue names of the beads that are neither ordinary nor telomeres:
#: those of an annotation (CEN…).
_PLAIN_RESIDUES = {"BED", "TEL"}

#: An ATOM record, as pyastis.utils.coordinates_to_pdb writes it: residue
#: name, chain, residue number (the bin's), x, y and z.
_ATOM = re.compile(r"^ATOM\s+\d+\s+CA\s+(\S+) (\S)\s*(\d+)\s{4}(.{8})(.{8})(.{8})")
#: REMARK 4: the chromosome and the bins of a chain.
_CHAIN = re.compile(r"^REMARK\s+4 Chain (\S): (\S+), bins (\d+)-(\d+)")
#: A log's file name, which names its run's sample and its start.
_LOG_NAME = re.compile(rf"\.{LOG_TOOL}_(\d{{14}})\.log$")


def _line_pattern(line: str) -> re.Pattern:
    """A line of pyastis.log, its {fields} as numbers to read."""
    pattern = re.escape(line)
    for name in re.findall(r"\{(\w+)\}", line):
        pattern = pattern.replace(re.escape("{" + name + "}"), rf"(?P<{name}>\d+)")
    return re.compile(pattern)


_CONTACT_MAP = _line_pattern(CONTACT_MAP_LINE)
_FILTERED = _line_pattern(FILTERED_LINE)


# ---------------------------------------------------------------------------
# What the run left
# ---------------------------------------------------------------------------


@dataclass
class Structure:
    """A structure of a run, as its PDB file holds it.

    Attributes:
        path: The PDB file.
        beads: One row per bead with coordinates: chain, residue (the bin's
            rank in the file, from 1), name (BED, TEL or an annotation's), x, y, z.
        chains: The chromosome and the first and last bins of each chain, by
            chain (REMARK 4), empty for a PDB file without them.
    """

    path: Path
    beads: pd.DataFrame
    chains: dict = field(default_factory=dict)

    def chromosome(self, chain: str) -> str:
        """The chromosome of a chain, or the chain without REMARK 4."""
        return self.chains[chain][0] if chain in self.chains else chain


def read_pdb(path: str | Path) -> Structure:
    """Read a structure written by pyastis (see pyastis.utils.coordinates_to_pdb)."""
    rows, chains = [], {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            atom = _ATOM.match(line)
            if atom:
                name, chain, residue, x, y, z = atom.groups()
                rows.append((chain, int(residue), name, float(x), float(y), float(z)))
                continue
            remark = _CHAIN.match(line)
            if remark:
                chain, chromosome, first, last = remark.groups()
                chains[chain] = (chromosome, int(first), int(last))
    beads = pd.DataFrame(rows, columns=pd.Index(["chain", "residue", "name", "x", "y", "z"]))
    return Structure(Path(path), beads, chains)


@dataclass
class RunLog:
    """What a run's log says (see pyastis.log): its header, and the size of
    its contact map.

    Attributes:
        path: The log file.
        date: When the run started, as its header gives it.
        cmd: The run's command line.
        parameters: Each parameter of the header, by name, as text.
        bins, contacts, filtered: The size of the contact map, and the bins
            that the filter left out (None when the log does not say).
    """

    path: Path
    date: str | None = None
    cmd: str | None = None
    parameters: dict = field(default_factory=dict)
    bins: int | None = None
    contacts: int | None = None
    filtered: int | None = None


def find_log(prefix: str | Path) -> Path | None:
    """The log of the latest run of output prefix ``prefix``, beside it
    (``<sample>.pyastis_<YYYYMMDDHHMMSS>.log``), or None."""
    prefix = Path(prefix)
    found = [path for path in prefix.parent.glob(f"{prefix.name}.{LOG_TOOL}_*.log") if _LOG_NAME.search(path.name)]
    if not found:
        return None
    # The names differ by their time stamp alone, which sorts as the runs started.
    return max(found, key=lambda path: (path.name, path.stat().st_mtime))


def read_log(path: str | Path) -> RunLog:
    """Read a run's log: the parameters of its header, and the lines that
    tell the size of its contact map."""
    log = RunLog(Path(path))
    in_header = True
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if in_header:
                if line == "---":
                    in_header = False
                    continue
                if not line.startswith("## ") or ": " not in line:
                    continue
                name, _, value = line[3:].partition(": ")
                if name == "date":
                    log.date = value
                elif name == "cmd":
                    log.cmd = value
                elif name != LOG_TOOL:
                    log.parameters[name] = value
                continue
            found = _CONTACT_MAP.search(line)
            if found:
                log.bins, log.contacts = int(found["bins"]), int(found["contacts"])
            found = _FILTERED.search(line)
            if found:
                log.filtered = int(found["filtered"])
    return log


def _value(text: str | None):
    """A parameter of the log's header as a value: None, a boolean, a number,
    or the text."""
    if text is None or text == "None":
        return None
    if text in ("True", "False"):
        return text == "True"
    for kind in (int, float):
        try:
            return kind(text)
        except ValueError:
            pass
    return text


def structures_of(prefix: str | Path, method: str | None = None) -> dict[str, Structure]:
    """The structures of a run, by name: mds, and refined when the run went
    further. When the PDB files of both methods are there, the refined one
    is that of method (the log's), else the newest."""
    prefix = Path(prefix)
    found = {}
    mds = prefix.parent / f"{prefix.name}.mds.pdb"
    if mds.is_file():
        found["mds"] = read_pdb(mds)
    refined = [prefix.parent / f"{prefix.name}.{suffix}.pdb" for suffix in METHOD_OF_SUFFIX]
    refined = [path for path in refined if path.is_file()]
    if method in METHOD_SUFFIXES and len(refined) > 1:
        refined = [path for path in refined if path.name.endswith(f".{METHOD_SUFFIXES[method]}.pdb")] or refined
    if refined:
        found["refined"] = read_pdb(max(refined, key=lambda path: path.stat().st_mtime))
    return found


def _method(structure: Structure) -> str:
    """The method of a refined structure, from its file's name."""
    return METHOD_OF_SUFFIX[structure.path.name.rsplit(".", 2)[-2]]


# ---------------------------------------------------------------------------
# The numbers
# ---------------------------------------------------------------------------


def _round(value: float | None) -> float | None:
    """A distance, to 4 decimals: the coordinates have 3."""
    return None if value is None or not math.isfinite(value) else round(float(value), 4)


def _radius_of_gyration(xyz: np.ndarray) -> float | None:
    """The root mean square distance of the beads to their centre."""
    if len(xyz) == 0:
        return None
    return _round(float(np.sqrt(((xyz - xyz.mean(axis=0)) ** 2).sum(axis=1).mean())))


def _bead_distance_mean(beads: pd.DataFrame) -> float | None:
    """The mean distance between the beads of consecutive bins of a chromosome."""
    distances = []
    for _, chain in beads.groupby("chain", sort=False):
        xyz = chain[["x", "y", "z"]].to_numpy()
        neighbours = np.diff(chain["residue"].to_numpy()) == 1
        distances.append(np.linalg.norm(np.diff(xyz, axis=0), axis=1)[neighbours])
    distances = np.concatenate(distances) if distances else np.array([])
    return _round(float(distances.mean())) if len(distances) else None


def structure_section(structure: Structure, bins: int | None) -> dict:
    """The numbers of a structure: its beads (with coordinates), the bins
    without, its telomeres and annotated beads, its radius of gyration and
    the mean distance between consecutive beads, in the structure's units."""
    beads = structure.beads
    xyz = beads[["x", "y", "z"]].to_numpy()
    return {
        "beads": len(beads),
        "beads_without_coordinates": bins - len(beads) if bins is not None else None,
        "telomeres": int((beads["name"] == "TEL").sum()),
        "annotated_beads": int((~beads["name"].isin(_PLAIN_RESIDUES)).sum()),
        "radius_of_gyration": _radius_of_gyration(xyz),
        "bead_distance_mean": _bead_distance_mean(beads),
    }


def chromosome_table(structures: dict[str, Structure]) -> pd.DataFrame:
    """One row per chromosome: its chain, its bins, and, for each structure,
    its beads and their radius of gyration."""
    first = next(iter(structures.values()))
    chains = dict.fromkeys([*first.chains, *first.beads["chain"].unique()])
    rows = []
    for chain in chains:
        row = {"chromosome": first.chromosome(chain), "chain": chain}
        bounds = first.chains.get(chain)
        row["bins"] = bounds[2] - bounds[1] + 1 if bounds else None
        for name, structure in structures.items():
            beads = structure.beads[structure.beads["chain"] == chain]
            row[f"{name}_beads"] = len(beads)
            row[f"{name}_radius_of_gyration"] = _radius_of_gyration(beads[["x", "y", "z"]].to_numpy())
        rows.append(row)
    return pd.DataFrame(rows)


def collect(prefix: str | Path) -> kit.Report:
    """The report of the run of output prefix ``prefix``, from its structures
    and its log (see the module's docstring).

    Raises:
        FileNotFoundError: When the run left no structure.
    """
    prefix = Path(prefix)
    sample = prefix.name
    log_path = find_log(prefix)
    log = read_log(log_path) if log_path is not None else None
    parameters = log.parameters if log is not None else {}
    structures = structures_of(prefix, parameters.get("method"))
    if not structures:
        raise FileNotFoundError(
            f"No structure of the run {prefix}: neither {sample}.mds.pdb nor {sample}.nb.pdb "
            f"nor {sample}.poisson.pdb in {prefix.parent}"
        )
    logger.debug(
        f"The report of {prefix}, from {', '.join(s.path.name for s in structures.values())}"
        + (f" and {log_path.name}" if log_path else "")
    )

    run = {key: _value(parameters.get(name)) for name, key in RUN_KEYS.items()}
    run["model"] = _method(structures["refined"]) if "refined" in structures else "mds"
    run["started"] = log.date if log is not None else None

    first = next(iter(structures.values()))
    if first.chains:
        bins = sum(last - start + 1 for _, start, last in first.chains.values())
    else:
        bins = log.bins if log is not None else None
    filtered = log.filtered if log is not None else None
    contact_map = {
        "bins": bins,
        "chromosomes": len(dict.fromkeys([*first.chains, *first.beads["chain"].unique()])),
        "contacts": log.contacts if log is not None else None,
        "filtered_bins": filtered,
        "filtered_pct": 100 * filtered / bins if filtered is not None and bins else None,
    }

    sections = {
        "report": kit.report_section(
            TOOL, sample, {"prefix": str(prefix), "log": log_path.name if log_path is not None else None}
        ),
        "run": run,
    }
    if log is not None and log.cmd:
        sections["commands"] = {"pipeline": log.cmd}
    sections["contact_map"] = contact_map
    for name, structure in structures.items():
        section = structure_section(structure, bins)
        if name == "refined":
            section = {"method": _method(structure), **section}
        sections[name] = section
    return kit.Report(
        sections=sections,
        tables={"chromosomes": chromosome_table(structures)},
        plots={"structures": structures},
    )


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------

#: The colours of the beads that `pyastis view` shows too: telomeres in
#: yellow, annotations (centromeres) in red.
TELOMERE_COLOUR = "#d4a017"
ANNOTATION_COLOUR = "#d62728"


def structure_figure(structure: Structure) -> dict:
    """A structure in 3D, for plotly.js: each chromosome a line through its
    beads, the telomeres and the annotated beads as markers on it."""
    data = []
    beads = structure.beads
    for chain, part in beads.groupby("chain", sort=False):
        chromosome = structure.chromosome(str(chain))
        data.append(
            {
                "type": "scatter3d",
                "mode": "lines+markers",
                "name": chromosome,
                "x": part["x"].tolist(),
                "y": part["y"].tolist(),
                "z": part["z"].tolist(),
                "customdata": part["residue"].tolist(),
                "line": {"width": 4},
                "marker": {"size": 2},
                "hovertemplate": f"{chromosome}<br>bin %{{customdata}}<extra></extra>",
            }
        )
    for label, chosen, colour, symbol in (
        ("Telomeres", beads["name"] == "TEL", TELOMERE_COLOUR, "diamond"),
        ("Annotated beads", ~beads["name"].isin(_PLAIN_RESIDUES), ANNOTATION_COLOUR, "circle"),
    ):
        part = beads[chosen]
        if part.empty:
            continue
        names = [
            f"{structure.chromosome(chain)}, bin {residue} ({name})"
            for chain, residue, name in part[["chain", "residue", "name"]].itertuples(index=False)
        ]
        data.append(
            {
                "type": "scatter3d",
                "mode": "markers",
                "name": label,
                "x": part["x"].tolist(),
                "y": part["y"].tolist(),
                "z": part["z"].tolist(),
                "text": names,
                "marker": {"size": 6, "color": colour, "symbol": symbol},
                "hovertemplate": "%{text}<extra></extra>",
            }
        )
    hidden = {"showticklabels": False, "title": {"text": ""}}
    return {
        "data": data,
        "layout": {
            "height": 560,
            "margin": {"l": 0, "r": 0, "t": 10, "b": 0},
            "scene": {"aspectmode": "data", "xaxis": hidden, "yaxis": hidden, "zaxis": hidden},
            "legend": {"itemsizing": "constant"},
        },
    }


def chromosome_figure(table: pd.DataFrame, names: list[str]) -> dict:
    """The radius of gyration of each chromosome, in each structure."""
    labels = {"mds": "MDS", "refined": "Refined"}
    return {
        "data": [
            {
                "type": "bar",
                "name": labels.get(name, name),
                "x": table["chromosome"].tolist(),
                "y": table[f"{name}_radius_of_gyration"].tolist(),
                "hovertemplate": "%{x}: %{y:.3f}<extra>" + labels.get(name, name) + "</extra>",
            }
            for name in names
        ],
        "layout": {
            "height": 360,
            "barmode": "group",
            "margin": {"t": 10},
            "xaxis": {"title": {"text": "Chromosome"}},
            "yaxis": {"title": {"text": "Radius of gyration"}},
        },
    }


def figures(report: kit.Report) -> dict:
    """The page's plots, by the id of their place."""
    structures = report.plots["structures"]
    found = {f"plot-{name}": structure_figure(structure) for name, structure in structures.items()}
    found["plot-chromosomes"] = chromosome_figure(report.tables["chromosomes"], list(structures))
    return found


def _links(report: kit.Report, outdir: Path) -> dict:
    """The run's outputs beside the page, which its Files section lists: those
    there, then the report's other two files, which are written before it."""
    sample = report.sample
    refined = [f"{suffix}.{extension}" for suffix in METHOD_OF_SUFFIX for extension in ("pdb", "txt")]
    names = [f"{sample}.{suffix}" for suffix in ("mds.pdb", "mds.txt", *refined, "matrix.txt", "bins.bed")]
    log = report.sections["report"].get("log")
    if log:
        names.append(log)
    txt, _html, mqc = kit.report_files(sample)
    return {"files": [name for name in names if (outdir / name).is_file()] + [txt, mqc]}


def write_report(prefix: str | Path) -> list[str]:
    """Write the report of the run of output prefix ``prefix`` beside it (see
    the module's docstring), replacing an earlier one, and log it.

    Returns:
        The paths of report.txt, report.html and report_mqc.yaml.
    """
    prefix = Path(prefix)
    report = collect(prefix)
    outdir = prefix.parent
    inputs = {}
    if report.sections["run"].get("input"):
        inputs["Input"] = report.sections["run"]["input"]
    inputs["Prefix"] = str(prefix)
    paths = kit.write_report(report, outdir, TOOL, figures=figures(report), links=_links(report, outdir), inputs=inputs)
    logger.info(f"The report of the run: {', '.join(paths)}")
    return paths
