"""Model 3D structure by executing the Pastis 3D structure inference pipeline."""

from pathlib import Path

import cloup
import click

from ..pastis3d import build_3d_structure


@cloup.command()
@cloup.argument("matrix_file", type=cloup.Path(exists=True, dir_okay=False))
@cloup.argument("bed_file", type=cloup.Path(exists=True, dir_okay=False))
@cloup.argument("output_prefix", type=cloup.Path(exists=False, dir_okay=False))
@cloup.option(
    "--percentage-to-filter",
    "-p",
    type=float,
    default=0.02,
    help="Percentage of low-count bins to filter (default: 0.02)",
)
@cloup.option(
    "--alpha",
    "-a",
    type=float,
    default=-3,
    help="Alpha parameter for negative binomial model (default: -3)",
)
@cloup.option(
    "--beta",
    "-b",
    type=float,
    default=1,
    help="Beta parameter for negative binomial model (default: 1)",
)
@cloup.option(
    "--max-ice-iter",
    "-i",
    type=int,
    default=300,
    help="Maximum iterations for ICE normalization (default: 300)",
)
@cloup.option(
    "--seed",
    "-s",
    type=int,
    default=0,
    help="Random seed for reproducibility (default: 0)",
)
@cloup.option(
    "--method",
    type=cloup.Choice(["poisson", "negative_binomial"]),
    default="negative_binomial",
    help="Statistical model to use for structure inference (default: negative_binomial)",
)
@cloup.option(
    "--mds-only",
    "-m",
    is_flag=True,
    help="Use only MDS estimate without negative binomial refinement (faster but less accurate)",
)
@cloup.option(
    "--quiet",
    "-q",
    is_flag=True,
    help="Suppress progress messages",
)
def model(
    matrix_file,
    bed_file,
    output_prefix,
    percentage_to_filter,
    alpha,
    beta,
    max_ice_iter,
    seed,
    method,
    mds_only,
    quiet,
):
    """
    Build 3D genome structure using Pastis-NB from a contact matrix and corresponding BED file.

        MATRIX_FILE: Contact matrix file (.txt format)

        BED_FILE: Genomic bins file (.bed format)

        OUTPUT_PREFIX: Output file prefix for generated files (.txt, .pdb)

    This command performs the complete pipeline:

        1. Load contact matrix and genomic bins
        2. Normalize contacts using ICE
        3. Estimate 3D structure using MDS (and optionally statistical refinement)

    Output files:

        <output_prefix>.mds.txt: MDS coordinates
        <output_prefix>.<method>.txt: Refined coordinates (if not --mds-only)

    Use --method to choose between 'poisson' or 'negative_binomial' statistical models.
    Use --mds-only for faster computation with MDS estimate only.
    """
    verbose = not quiet

    if verbose:
        click.echo(f"Starting Pastis 3D structure inference...")
        click.echo(f"Matrix file: {matrix_file}")
        click.echo(f"BED file: {bed_file}")
        click.echo(f"Output prefix: {output_prefix}")
        click.echo(f"Method: {method}")
        mode = "MDS-only" if mds_only else f"MDS + {method}"
        click.echo(f"Mode: {mode}")
        if not mds_only:
            click.echo(
                f"Parameters: alpha={alpha}, beta={beta}, filter={percentage_to_filter}"
            )

    # Run the complete pipeline
    coordinates = build_3d_structure(
        matrix_file=Path(matrix_file),
        bed_file=Path(bed_file),
        output_prefix=output_prefix,
        method=method,
        percentage_to_filter=percentage_to_filter,
        alpha=alpha,
        beta=beta,
        max_ice_iter=max_ice_iter,
        seed=seed,
        mds_only=mds_only,
        verbose=verbose,
    )

    if verbose:
        click.echo(f"\n✅ Pastis modeling completed successfully!")
        click.echo(f"Final 3D coordinates file: {coordinates}")
