"""Pipeline command for executing the complete pyastis workflow."""

from pathlib import Path
import tempfile
import os

import cloup
import click

from pyastis.cli.parse import parse
from pyastis.cli.model import model
from pyastis.cli.convert import convert


@cloup.command()
@cloup.argument("cool_file", type=cloup.Path(exists=True, dir_okay=False))
@cloup.argument("output_prefix", type=cloup.Path(exists=False, dir_okay=False))
@cloup.option(
    "--resolution",
    "-r",
    type=int,
    default=None,
    help="Resolution to use from multi-resolution cool file (.mcool). If not specified, uses the file as-is.",
)
@cloup.option(
    "--region",
    "-R",
    type=str,
    default=None,
    help="Genomic region to extract (format: chr:start-end, e.g., chrI:10000-50000). If not specified, extracts all data.",
)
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
    "--mds-only",
    "-m",
    is_flag=True,
    help="Use only MDS estimate without negative binomial refinement (faster but less accurate)",
)
@cloup.option(
    "--annotation-bed",
    type=cloup.Path(exists=True, dir_okay=False),
    default=None,
    help="BED file with annotations for labeling residues in PDB output",
)
@cloup.option(
    "--keep-intermediate",
    "-k",
    is_flag=True,
    help="Keep intermediate files (matrix.txt, bins.bed, coordinates.txt)",
)
@cloup.option(
    "--quiet",
    "-q",
    is_flag=True,
    help="Suppress progress messages",
)
def pipeline(
    cool_file,
    output_prefix,
    resolution,
    region,
    percentage_to_filter,
    alpha,
    beta,
    max_ice_iter,
    seed,
    mds_only,
    annotation_bed,
    keep_intermediate,
    quiet,
):
    """
    Complete pyastis pipeline: parse cool file, model 3D structure, and convert to PDB.

        COOL_FILE: Input cool/mcool file

        OUTPUT_PREFIX: Output prefix for final files

    This pipeline performs:

        1. Parse cool file to extract matrix and bins
        2. Model 3D structure using MDS (and optionally negative binomial refinement)
        3. Convert coordinates to PDB with multi-chain structure

    Output files:

        <output_prefix>.mds.pdb: PDB from MDS coordinates
        <output_prefix>.nb.pdb: PDB from refined coordinates (if not --mds-only)

    Use --keep-intermediate to preserve matrix.txt, bins.bed, and coordinate files.
    """
    verbose = not quiet

    if verbose:
        click.echo("🧬 Starting pyastis pipeline...")
        click.echo(f"  Input: {cool_file}")
        click.echo(f"  Output prefix: {output_prefix}")
        if region:
            click.echo(f"  Region: {region}")
        if resolution:
            click.echo(f"  Resolution: {resolution}")
        mode = "MDS-only" if mds_only else "MDS + negative binomial"
        click.echo(f"  Mode: {mode}")

    # Create temporary directory for intermediate files
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        intermediate_prefix = temp_path / "intermediate"

        # Step 1: Parse cool file
        if verbose:
            click.echo("\n📊 Step 1: Parsing cool file...")

        # Invoke parse command
        ctx = click.Context(parse)
        ctx.invoke(
            parse,
            cool_file=cool_file,
            resolution=resolution,
            output_prefix=str(intermediate_prefix),
            region=region,
        )

        matrix_file = intermediate_prefix.with_suffix(".matrix.txt")
        bed_file = intermediate_prefix.with_suffix(".bins.bed")

        if not matrix_file.exists() or not bed_file.exists():
            raise click.ClickException("Parse step failed to generate expected files")

        # Step 2: Model 3D structure
        if verbose:
            click.echo("\n🎯 Step 2: Modeling 3D structure...")

        coords_prefix = temp_path / "coords"
        ctx = click.Context(model)
        ctx.invoke(
            model,
            matrix_file=str(matrix_file),
            bed_file=str(bed_file),
            output_prefix=str(coords_prefix),
            percentage_to_filter=percentage_to_filter,
            alpha=alpha,
            beta=beta,
            max_ice_iter=max_ice_iter,
            seed=seed,
            mds_only=mds_only,
            quiet=quiet,
        )

        # Check which coordinate files were generated
        coords_mds_file = coords_prefix.with_suffix(".mds.txt")
        coords_nb_file = coords_prefix.with_suffix(".nb.txt")

        if not coords_mds_file.exists():
            raise click.ClickException("Model step failed to generate MDS coordinates")

        # Step 3: Convert to PDB
        if verbose:
            click.echo("\n🧪 Step 3: Converting to PDB...")

        # Convert MDS coordinates
        ctx = click.Context(convert)
        ctx.invoke(
            convert,
            coordinates_file=str(coords_mds_file),
            bed_file=str(bed_file),
            output_prefix=str(Path(output_prefix).with_suffix(".mds")),
            annotations=annotation_bed,
            quiet=quiet,
        )

        # Convert NB coordinates if available
        if not mds_only and coords_nb_file.exists():
            ctx = click.Context(convert)
            ctx.invoke(
                convert,
                coordinates_file=str(coords_nb_file),
                bed_file=str(bed_file),
                output_prefix=str(Path(output_prefix).with_suffix(".nb")),
                annotations=annotation_bed,
                quiet=quiet,
            )

        # Copy intermediate files if requested
        if keep_intermediate:
            final_prefix = Path(output_prefix)

            # Copy matrix and bed files
            import shutil

            shutil.copy2(matrix_file, final_prefix.with_suffix(".matrix.txt"))
            shutil.copy2(bed_file, final_prefix.with_suffix(".bins.bed"))

            # Copy coordinate files
            shutil.copy2(coords_mds_file, final_prefix.with_suffix(".mds.txt"))
            if coords_nb_file.exists():
                shutil.copy2(coords_nb_file, final_prefix.with_suffix(".nb.txt"))

            if verbose:
                click.echo("📁 Intermediate files preserved")

    if verbose:
        click.echo("\n✅ Pipeline completed successfully!")
        click.echo(f"📄 Output files:")
        click.echo(f"  {Path(output_prefix).with_suffix('.mds.pdb')}")
        if not mds_only:
            click.echo(f"  {Path(output_prefix).with_suffix('.nb.pdb')}")

        if keep_intermediate:
            click.echo(f"📁 Intermediate files:")
            click.echo(f"  {Path(output_prefix).with_suffix('.matrix.txt')}")
            click.echo(f"  {Path(output_prefix).with_suffix('.bins.bed')}")
            click.echo(f"  {Path(output_prefix).with_suffix('.mds.txt')}")
            if not mds_only:
                click.echo(f"  {Path(output_prefix).with_suffix('.nb.txt')}")
