"""Convert 3D coordinates to PDB format."""

import logging
from pathlib import Path

import cloup
import numpy as np

from ..log import configure
from ..utils import annotate_bins, coordinates_to_pdb, mark_telomeres
from .options import quiet_option, verbose_option

logger = logging.getLogger(__name__)


def convert_structure(
    coordinates_file: str | Path,
    bed_file: str | Path,
    output_prefix: str,
    annotations: str | Path | None = None,
) -> tuple[Path, Path]:
    """Write a structure as a PDB file, and the table of its beads: what
    `pyastis convert` does.

    Returns:
        <output_prefix>.pdb and <output_prefix>.txt.
    """
    logger.info("Converting 3D coordinates to PDB format...")
    logger.debug(f"Coordinates file: {coordinates_file}")
    logger.debug(f"BED file: {bed_file}")
    logger.debug(f"Output prefix: {output_prefix}")

    # Import bed file and mark telomeres
    bed_df = mark_telomeres(Path(bed_file))

    # Annotate from annotation file if provided
    if annotations is not None:
        logger.info("Annotating genomic bins from BED file...")
        bed_df = annotate_bins(bed_df, annotation_file=Path(annotations))

    # Import coordinates
    coordinates = np.loadtxt(Path(coordinates_file))

    # Convert to PDB
    out_pdb = Path(f"{output_prefix}.pdb")
    out_txt = Path(f"{output_prefix}.txt")
    coordinates_to_pdb(coordinates, bed_df, out_pdb)
    bed_df["ID"] = range(1, len(bed_df) + 1)
    bed_df.to_csv(out_txt, sep="\t", header=True, index=False)

    logger.info(f"Conversion completed: {out_pdb}, and the annotated bins in {out_txt}")
    return out_pdb, out_txt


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
@verbose_option
@quiet_option
def convert(
    coordinates_file,
    bed_file,
    annotations,
    output_prefix,
    verbose,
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
    configure(verbose, quiet)
    out_pdb, _ = convert_structure(coordinates_file, bed_file, output_prefix, annotations=annotations)
    logger.info(f"To visualize the structure: pyastis view {out_pdb} figure.png")
