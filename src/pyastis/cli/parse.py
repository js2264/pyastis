"""Parse command for extracting data from cool files."""

from pathlib import Path

import click
import cloup
import cooler
import pandas as pd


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
def parse(cool_file, resolution, output_prefix, region):
    """
    Parse a cool file and extract bins and matrix data.

    Creates two output files:

        - <output_prefix>.bins.bed: Genomic bins (chrom, start, end)
        - <output_prefix>.matrix.txt: Contact matrix

    Use --region to extract only a specific genomic region (e.g., chrI:10000-50000).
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
            click.echo(
                "Warning: --resolution specified but file doesn't appear to be .mcool",
                err=True,
            )

    # Load the cool file
    click.echo(f"Loading cooler file: {cool_path}")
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

            click.echo(f"Extracting region {chrom}:{start}-{end}")

            # Extract bins for the specified region
            bins = m.bins().fetch(f"{chrom}:{start}-{end}")
            bins = bins.iloc[:, 0:3]  # Keep only chrom, start, end columns

            # Extract contact matrix for the region
            csv = m.matrix(balance=False).fetch(f"{chrom}:{start}-{end}")

        except (ValueError, KeyError) as e:
            click.echo(f"Error parsing region '{region}': {e}", err=True)
            raise click.Abort() from e
    else:
        # Extract bins for all chromosomes
        click.echo("Extracting genomic bins...")
        chrs = m.chromnames
        bins = []
        for chr in chrs:
            bins_chr = m.bins().fetch(chr)
            bins.append(bins_chr.iloc[:, 0:3])

        bins = pd.concat(bins, axis=0)

        # Extract and save contact matrix
        click.echo("Extracting contact matrix...")
        csv = m.matrix(balance=False)[:]

    # Save bins to .bins.bed file
    bed_file = f"{output_prefix}.bins.bed"
    click.echo(f"Writing bins to {bed_file}")
    bins.to_csv(bed_file, sep="\t", header=False, index=False)

    # Save contact matrix
    matrix_file = f"{output_prefix}.matrix.txt"
    click.echo(f"Writing matrix to {matrix_file}")
    pd.DataFrame(csv).to_csv(matrix_file, sep="\t", header=False, index=False)

    click.echo(f"✓ Successfully created {bed_file} and {matrix_file}")
