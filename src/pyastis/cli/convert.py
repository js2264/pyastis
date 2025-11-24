"""Convert 3D coordinates to PDB format."""

from pathlib import Path

import cloup
import click
import numpy as np

from ..utils import annotate_bins, mark_telomeres, coordinates_to_pdb


@cloup.command()
@cloup.option(
    "--annotations",
    "-a",
    type=cloup.Path(exists=True, dir_okay=False),
    default=None,
    help="Optional annotation file (.bed format) to annotate genomic bins",
)
@cloup.argument("coordinates_file", type=cloup.Path(exists=True, dir_okay=False))
@cloup.argument("bed_file", type=cloup.Path(exists=True, dir_okay=False))
@cloup.argument("output_prefix", type=cloup.Path(exists=False, dir_okay=False))
@cloup.option(
    "--quiet",
    "-q",
    is_flag=True,
    help="Suppress progress messages",
)
def convert(
    coordinates_file,
    bed_file,
    annotations,
    output_prefix,
    quiet,
):
    """
    Convert 3D coordinates to PDB format from a coordinates file and corresponding BED file.

        COORDINATES_FILE: 3D coordinates file (.txt format)

        BED_FILE: Genomic bins file (.bed format)

        OUTPUT_PREFIX: Output file prefix for generated files (.txt, .pdb)

    This command converts 3D coordinates to PDB format:

        1. Load 3D coordinates and genomic bins
        2. Generate PDB file with multi-chain structure (one chain per chromosome)
        3. Add CONECT records for visualization

    Output files:

        <output_prefix>.pdb: Final multi-chromosome PDB
    """
    verbose = not quiet

    if verbose:
        click.echo(f"Converting 3D coordinates to PDB format...")
        click.echo(f"Coordinates file: {coordinates_file}")
        click.echo(f"BED file: {bed_file}")
        click.echo(f"Output prefix: {output_prefix}")

    # Import bed file and mark telomeres
    bed_df = mark_telomeres(Path(bed_file), verbose)

    # Annotate from annotation file if provided
    if annotations is not None:
        if verbose:
            click.echo(f"Annotating genomic bins from BED file...")
        bed_df = annotate_bins(
            bed_df,
            annotation_file=Path(annotations),
            annotation_column="annot",
            verbose=verbose,
        )

    # Import coordinates
    coordinates = np.loadtxt(Path(coordinates_file))

    # Convert to PDB
    out_pdb = Path(f"{output_prefix}.pdb")
    out = coordinates_to_pdb(coordinates, bed_df, out_pdb, verbose)

    if verbose:
        click.echo(f"\n✅ Conversion completed successfully!")
        click.echo(f"Final multi-chain PDB file: {out_pdb}")
        click.echo(f"\nYou can visualize the structure with PyMOL:")
        click.echo(f"  pymol {out_pdb}")
