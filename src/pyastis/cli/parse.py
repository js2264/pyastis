"""Parse command for extracting data from cool files."""

import logging
from pathlib import Path

import click
import cloup
import cooler
import pandas as pd

from ..log import configure
from .options import quiet_option, verbose_option

logger = logging.getLogger(__name__)


def parse_cool(
    cool_file: str,
    resolution: int | None = None,
    output_prefix: str | None = None,
    region: str | None = None,
) -> tuple[Path, Path]:
    """Write the bins and the raw contact matrix of a cool file, or of one
    resolution of a .mcool file: what `pyastis parse` does.

    Returns:
        <output_prefix>.bins.bed and <output_prefix>.matrix.txt.
    """
    # Determine output prefix
    if output_prefix is None:
        base_path = Path(cool_file)
        output_prefix = base_path.stem.split("^")[0]

    # Construct the cool file path with resolution if specified
    cool_path = cool_file
    if resolution is not None:
        if cool_file.endswith(".mcool"):
            cool_path = f"{cool_file}::/resolutions/{resolution}"
        else:
            logger.warning("--resolution specified but file doesn't appear to be .mcool")

    # Load the cool file
    logger.info(f"Loading cooler file: {cool_path}")
    m = cooler.Cooler(cool_path)

    # Parse region if specified
    if region:
        try:
            # Parse region string (e.g., "chrI:10000-50000")
            if ":" not in region or "-" not in region:
                raise ValueError("Region must be in format chr:start-end")

            chrom, coords = region.split(":", 1)
            start, end = coords.split("-", 1)
            start = int(start)
            end = int(end)

            logger.info(f"Extracting region {chrom}:{start}-{end}")

            # Extract bins for the specified region
            bins = m.bins().fetch(f"{chrom}:{start}-{end}")
            bins = bins.iloc[:, 0:3]  # Keep only chrom, start, end columns

            # Extract contact matrix for the region
            csv = m.matrix(balance=False).fetch(f"{chrom}:{start}-{end}")

        except (ValueError, KeyError) as e:
            logger.error(f"Error parsing region '{region}': {e}")
            raise click.Abort() from e
    else:
        # Extract bins for all chromosomes
        logger.info("Extracting genomic bins...")
        chrs = m.chromnames
        bins = []
        for chr in chrs:
            bins_chr = m.bins().fetch(chr)
            bins.append(bins_chr.iloc[:, 0:3])

        bins = pd.concat(bins, axis=0)

        # Extract and save contact matrix
        logger.info("Extracting contact matrix...")
        csv = m.matrix(balance=False)[:]

    # Save bins to .bins.bed file
    bed_file = Path(f"{output_prefix}.bins.bed")
    logger.info(f"Writing bins to {bed_file}")
    bins.to_csv(bed_file, sep="\t", header=False, index=False)

    # Save contact matrix
    matrix_file = Path(f"{output_prefix}.matrix.txt")
    logger.info(f"Writing matrix to {matrix_file}")
    pd.DataFrame(csv).to_csv(matrix_file, sep="\t", header=False, index=False)

    logger.info(f"Successfully created {bed_file} and {matrix_file}")
    return bed_file, matrix_file


@cloup.command()
@cloup.argument("cool_file", type=cloup.Path(exists=True, dir_okay=False))
@cloup.option(
    "--resolution",
    "-r",
    type=int,
    default=None,
    help="Resolution to use from multi-resolution cool file (.mcool). If not specified, uses the file as-is.",
)
@cloup.option(
    "--output-prefix",
    "-o",
    type=str,
    default=None,
    help="Output prefix for .bins.bed and .matrix.txt files. Default is the base name of the input file.",
)
@cloup.option(
    "--region",
    "-R",
    type=str,
    default=None,
    help="Genomic region to extract (format: chr:start-end, e.g., chrI:10000-50000). If not specified, extracts all data.",
)
@verbose_option
@quiet_option
def parse(cool_file, resolution, output_prefix, region, verbose, quiet):
    """
    Parse a cool file and extract bins and matrix data.

    Creates two output files:

        - <output_prefix>.bins.bed: Genomic bins (chrom, start, end)
        - <output_prefix>.matrix.txt: Contact matrix

    Use --region to extract only a specific genomic region (e.g., chrI:10000-50000).
    """
    configure(verbose, quiet)
    parse_cool(cool_file, resolution=resolution, output_prefix=output_prefix, region=region)
