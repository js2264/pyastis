"""Model 3D structure by executing the Pastis 3D structure inference pipeline."""

import logging
from pathlib import Path

import cloup

from ..log import configure
from ..pastis3d import build_3d_structure
from .options import quiet_option, verbose_option

logger = logging.getLogger(__name__)


def model_structure(
    matrix_file: str | Path,
    bed_file: str | Path,
    output_prefix: str,
    percentage_to_filter: float = 0.02,
    alpha: float = -3,
    beta: float = 1,
    max_ice_iter: int = 300,
    seed: int = 0,
    method: str = "negative_binomial",
    mds_only: bool = False,
) -> tuple[Path, Path | None]:
    """Estimate the structure of a contact matrix, and refine it: what
    `pyastis model` does.

    Returns:
        The MDS coordinates' file, and the refined ones' (None with mds_only).
    """
    logger.info("Starting Pastis 3D structure inference...")
    logger.debug(f"Matrix file: {matrix_file}")
    logger.debug(f"BED file: {bed_file}")
    logger.debug(f"Output prefix: {output_prefix}")
    mode = "MDS-only" if mds_only else f"MDS + {method}"
    logger.info(f"Mode: {mode}")
    if not mds_only:
        logger.info(f"Parameters: alpha={alpha}, beta={beta}, filter={percentage_to_filter}")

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
        verbose=True,
    )

    logger.info(f"Pastis modeling completed: {', '.join(str(path) for path in coordinates if path is not None)}")
    return coordinates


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
@verbose_option
@quiet_option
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
    verbose,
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
        <output_prefix>.nb.txt or .poisson.txt: Refined coordinates (if not --mds-only)

    Use --method to choose between 'poisson' or 'negative_binomial' statistical models.
    Use --mds-only for faster computation with MDS estimate only.
    """
    configure(verbose, quiet)
    model_structure(
        matrix_file,
        bed_file,
        output_prefix,
        percentage_to_filter=percentage_to_filter,
        alpha=alpha,
        beta=beta,
        max_ice_iter=max_ice_iter,
        seed=seed,
        method=method,
        mds_only=mds_only,
    )
