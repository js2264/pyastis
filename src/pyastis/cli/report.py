"""Report command: the report of a run, from what it left beside its output prefix."""

import logging
from pathlib import Path

import click
import cloup

from .._report import report_files
from ..log import configure
from ..report import write_report
from .options import quiet_option, verbose_option

logger = logging.getLogger(__name__)


@cloup.command(short_help="Write the report of a run from its structures and its log.")
@cloup.argument("output_prefix", type=cloup.Path(dir_okay=False))
@cloup.option("--force", is_flag=True, help="Replace the report of an earlier run of the prefix.")
@verbose_option
@quiet_option
def report(output_prefix, force, verbose, quiet):
    """
    Write the report of a run from what it left beside OUTPUT_PREFIX: its
    structures (<prefix>.mds.pdb, and <prefix>.nb.pdb or <prefix>.poisson.pdb)
    and its log (<sample>.pyastis_<YYYYMMDDHHMMSS>.log), if any.

    It writes, beside them: <sample>.report.txt, every number of the report;
    <sample>.report_mqc.yaml, the sample's row of MultiQC's General Statistics;
    and <sample>.report.html, a page with the structures in 3D. `pyastis
    pipeline` writes the same report at its end.
    """
    configure(verbose, quiet)
    prefix = Path(output_prefix)
    earlier = [prefix.parent / name for name in report_files(prefix.name) if (prefix.parent / name).exists()]
    if earlier and not force:
        raise click.ClickException(
            f"A report of {prefix} is there already ({', '.join(map(str, earlier))}): --force replaces it."
        )
    try:
        write_report(prefix)
    except FileNotFoundError as error:
        raise click.ClickException(str(error)) from error
