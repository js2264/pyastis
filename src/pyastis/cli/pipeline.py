"""Pipeline command for executing the complete pyastis workflow."""

import logging
import shutil
import tempfile
from pathlib import Path

import click
import cloup

from ..log import configure, end_log_file, flush_log_file, log_file_name, start_log_file
from ..pastis3d import METHOD_SUFFIXES
from ..report import write_report
from .convert import convert_structure
from .model import model_structure
from .options import verbose_option
from .parse import parse_cool

logger = logging.getLogger(__name__)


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
    "--annotations",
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
@verbose_option
@cloup.option(
    "--quiet",
    "-q",
    is_flag=True,
    help="Warnings and errors only on stderr: no progress messages (the log file keeps them).",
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
    method,
    mds_only,
    annotations,
    keep_intermediate,
    verbose,
    quiet,
):
    """
    Complete pyastis pipeline: parse cool file, model 3D structure, and convert to PDB.

        COOL_FILE: Input cool/mcool file

        OUTPUT_PREFIX: Output prefix for final files

    This pipeline performs:

        1. Parse cool file to extract matrix and bins
        2. Model 3D structure using MDS (and optionally statistical refinement)
        3. Convert coordinates to PDB with multi-chain structure

    Output files:

    \b
        <output_prefix>.mds.pdb: PDB from MDS coordinates
        <output_prefix>.nb.pdb or .poisson.pdb: PDB from refined coordinates (if not --mds-only)
        <sample>.report.txt, .report_mqc.yaml and .report.html: the report of the run
        <sample>.pyastis_<YYYYMMDDHHMMSS>.log: the log of the run

    Use --method to choose between 'poisson' or 'negative_binomial' statistical models.
    Use --keep-intermediate to preserve matrix.txt, bins.bed, and coordinate files.
    """
    configure(verbose, quiet)
    # The log of the run, beside its outputs, from its start (CONVENTIONS.md § 11).
    started = start_log_file(log_file_name(output_prefix), click.get_current_context(), verbose=verbose)
    try:
        written = run_pipeline(
            cool_file,
            output_prefix,
            resolution=resolution,
            region=region,
            percentage_to_filter=percentage_to_filter,
            alpha=alpha,
            beta=beta,
            max_ice_iter=max_ice_iter,
            seed=seed,
            method=method,
            mds_only=mds_only,
            annotations=annotations,
            keep_intermediate=keep_intermediate,
        )
        # The report of the run, at its end (CONVENTIONS.md § 12): it reads the log too.
        flush_log_file()
        written += [Path(path) for path in write_report(output_prefix)]
    except Exception as error:
        logger.error(f"The run stopped: {str(error) or type(error).__name__}")
        end_log_file(started)
        raise
    end_log_file(started, "Structures and report written", ", ".join(str(path) for path in written))


def run_pipeline(
    cool_file: str,
    output_prefix: str,
    resolution: int | None = None,
    region: str | None = None,
    percentage_to_filter: float = 0.02,
    alpha: float = -3,
    beta: float = 1,
    max_ice_iter: int = 300,
    seed: int = 0,
    method: str = "negative_binomial",
    mds_only: bool = False,
    annotations: str | None = None,
    keep_intermediate: bool = False,
) -> list[Path]:
    """Parse a cool file, model its structure and write it as PDB files: what
    `pyastis pipeline` does, but its log and its report.

    Returns:
        The PDB files written, then the intermediate files kept.
    """
    # The refined structure's files: <prefix>.nb.* or <prefix>.poisson.*, as model writes them.
    suffix = METHOD_SUFFIXES[method]
    final_prefix = Path(output_prefix)

    logger.info("Starting pyastis pipeline...")
    logger.info(f"Input: {cool_file}")
    logger.info(f"Output prefix: {output_prefix}")
    if region:
        logger.info(f"Region: {region}")
    if resolution:
        logger.info(f"Resolution: {resolution}")
    logger.info(f"Method: {method}")
    logger.info(f"Mode: {'MDS-only' if mds_only else f'MDS + {method}'}")

    written = []
    # Create temporary directory for intermediate files
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = Path(temp_dir)
        intermediate_prefix = temp_path / "intermediate"

        logger.info("Step 1: Parsing cool file...")
        bed_file, matrix_file = parse_cool(
            cool_file, resolution=resolution, output_prefix=str(intermediate_prefix), region=region
        )
        if not matrix_file.exists() or not bed_file.exists():
            raise click.ClickException("Parse step failed to generate expected files")  # pragma: no cover

        logger.info("Step 2: Modeling 3D structure...")
        coords_prefix = temp_path / "coords"
        coords_mds_file, coords_method_file = model_structure(
            matrix_file,
            bed_file,
            str(coords_prefix),
            percentage_to_filter=percentage_to_filter,
            alpha=alpha,
            beta=beta,
            max_ice_iter=max_ice_iter,
            seed=seed,
            method=method,
            mds_only=mds_only,
        )
        if not coords_mds_file.exists():
            raise click.ClickException("Model step failed to generate MDS coordinates")  # pragma: no cover

        logger.info("Step 3: Converting to PDB...")
        pdb, _ = convert_structure(coords_mds_file, bed_file, str(final_prefix.with_suffix(".mds")), annotations=annotations)
        written.append(pdb)
        if coords_method_file is not None:
            pdb, _ = convert_structure(
                coords_method_file, bed_file, str(final_prefix.with_suffix(f".{suffix}")), annotations=annotations
            )
            written.append(pdb)

        # Copy intermediate files if requested
        if keep_intermediate:
            kept = [
                (matrix_file, final_prefix.with_suffix(".matrix.txt")),
                (bed_file, final_prefix.with_suffix(".bins.bed")),
                (coords_mds_file, final_prefix.with_suffix(".mds.txt")),
            ]
            if coords_method_file is not None:
                kept.append((coords_method_file, final_prefix.with_suffix(f".{suffix}.txt")))
            for source, destination in kept:
                shutil.copy2(source, destination)
                written.append(destination)
            logger.info(f"Intermediate files preserved: {', '.join(str(destination) for _, destination in kept)}")

    logger.info("Pipeline completed successfully!")
    return written
