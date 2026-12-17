import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pyranges as pr

logger = logging.getLogger(__name__)


def _tell(verbose: bool, message: str) -> None:
    """Log a step of the work: at INFO when verbose, at DEBUG otherwise."""
    logger.log(logging.INFO if verbose else logging.DEBUG, message)


def mark_telomeres(
    bed_file: Path,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Add synthetic telomere beads at the ends of each chromosome.

    Args:
        bed_file: BED file with genomic bins
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        BED DataFrame with an additional 'is_telomere' column
    """
    _tell(verbose, "Adding telomere beads...")

    # Parse BED file
    bed_df = pd.read_csv(bed_file, sep="\t", header=None, names=["chr", "start", "stop"])

    # Add telomere column
    bed_df["is_telomere"] = False

    # Mark first and last bead of each chromosome as telomere
    for chr_name in bed_df["chr"].unique():
        chr_mask = bed_df["chr"] == chr_name
        chr_indices = bed_df[chr_mask].index.tolist()

        if len(chr_indices) > 0:
            bed_df.loc[chr_indices[0], "is_telomere"] = True  # First
            bed_df.loc[chr_indices[-1], "is_telomere"] = True  # Last

    n_telomeres = bed_df["is_telomere"].sum()
    _tell(verbose, f"Marked {n_telomeres} telomere beads (first and last of each chromosome)")

    return bed_df


def annotate_bins(
    bed_df: pd.DataFrame,
    annotation_file: Path,
    annotation_column: str = "annotation",
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Annotate genomic bins with overlapping features from another BED file using PyRanges.

    Args:
        bed_df: BED DataFrame with genomic bins
        annotation_file: Path to BED file with annotations
        annotation_column: Name of column to add with annotations
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        BED DataFrame with additional annotation column
    """
    if not annotation_file.is_file():
        raise FileNotFoundError(f"Annotation BED file not found: {annotation_file}")  # pragma: no cover

    _tell(verbose, f"Annotating overlaps with {annotation_file}")

    # Try to read annotation file with optional 4th column
    try:
        annot_df = pd.read_csv(
            annotation_file,
            sep="\t",
            header=None,
            names=["Chromosome", "Start", "End", "Name"],
            usecols=[0, 1, 2, 3],
        )
    except Exception:  # pragma: no cover
        annot_df = pd.read_csv(
            annotation_file,
            sep="\t",
            header=None,
            names=["Chromosome", "Start", "End"],
        )
        annot_df["Name"] = annot_df.apply(lambda row: f"{row['Chromosome']}:{row['Start']}-{row['End']}", axis=1)

    logger.debug(f"Loaded {len(bed_df)} genomic bins and {len(annot_df)} annotation features")
    logger.debug(f"Chromosomes in annotations: {sorted(annot_df['Chromosome'].unique())}")

    # Create PyRanges objects
    bed_df = bed_df.rename(columns={"chr": "Chromosome", "start": "Start", "stop": "End"})
    bed_gr = pr.PyRanges(bed_df)
    annot_gr = pr.PyRanges(annot_df)

    # Find overlaps
    overlaps = bed_gr.join(annot_gr, preserve_order=True)

    # Add annotation column
    bed_df[annotation_column] = ""

    if len(overlaps) > 0:
        overlaps_df = overlaps.df
        if len(overlaps_df) > 0 and "Name" in overlaps_df.columns:
            bed_df_merged = bed_df.merge(
                overlaps_df,
                left_on=["Chromosome", "Start", "End"],
                right_on=["Chromosome", "Start", "End"],
                how="left",
            )
            mask = bed_df_merged["Name"].notna()
            bed_df.loc[mask, annotation_column] = bed_df_merged.loc[mask, "Name"]

    # Convert back to original column names
    bed_df = bed_df.rename(columns={"Chromosome": "chr", "Start": "start", "End": "stop"})

    annotated_count = ((bed_df[annotation_column] != "") & (bed_df[annotation_column].notna())).sum()
    _tell(verbose, f"Annotated {annotated_count}/{len(bed_df)} bins ({annotated_count / len(bed_df) * 100:.1f}%)")

    return bed_df


def coordinates_to_pdb(
    coordinates: np.ndarray,
    bed_df: pd.DataFrame,
    output_file: Path,
    verbose: bool = True,
) -> Path:
    """
    Create PDB file with different chain IDs for different chromosomes
    and CONECT records for consecutive beads.

    Args:
        coordinates: 3D coordinates array (n_bins x 3)
        bed_df: DataFrame with genomic bins
        output_file: Output PDB file path
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        Path to the created PDB file
    """
    # Ensure output directory exists
    output_file.parent.mkdir(parents=True, exist_ok=True)
    if len(coordinates) != len(bed_df):
        raise ValueError("Mismatch between coordinates and BED file")  # pragma: no cover

    # Check coordinates validity
    bed_df["has_coords"] = ~(np.abs(coordinates) > 999).any(axis=1) & ~np.isnan(coordinates).any(axis=1)

    # Set residue names based on telomere status and annotations
    bed_df["res_name"] = "BED"  # Default residue name

    # Check if telomere column exists
    if "is_telomere" in bed_df.columns:
        bed_df.loc[bed_df["is_telomere"].eq(True), "res_name"] = "TEL"

    # Check if annotation column exists and override non-telomeres
    if "annotation" in bed_df.columns:
        not_telomere = bed_df["is_telomere"].eq(False) if "is_telomere" in bed_df.columns else True
        mask = not_telomere & (bed_df["annotation"].notna()) & (bed_df["annotation"] != "")
        if mask.any():
            bed_df.loc[mask, "res_name"] = bed_df.loc[mask, "annotation"].str.split(";").str[0].str[:3].str.upper()
    # Create chain IDs (A-Z, a-z)
    chromosomes = bed_df["chr"].unique()
    chain_ids = []
    for i in range(len(chromosomes)):
        chain_ids.append(chr(ord("A") + i))

    chr_to_chain = dict(zip(chromosomes, chain_ids, strict=True))

    # Position within chromosome
    bed_df["chr_position"] = bed_df.groupby("chr").cumcount()

    _tell(
        verbose, f"Writing PDB structure to {output_file}: {bed_df['has_coords'].sum()} of {len(bed_df)} beads with coordinates"
    )
    res_counts = bed_df["res_name"].value_counts()
    for res_name, count in res_counts.items():
        logger.debug(f"{res_name} residues: {count}")

    # The bins of each chromosome, as the residue numbers of its chain: the
    # bin's rank in the file, from 1 (REMARK 4 of the PDB file).
    chromosome_of_bin = bed_df["chr"].to_numpy()
    chain_bins = {}
    for chr_name, chain_id in chr_to_chain.items():
        positions = np.flatnonzero(chromosome_of_bin == chr_name)
        chain_bins[chain_id] = (chr_name, int(positions[0]) + 1, int(positions[-1]) + 1)
        logger.debug(f"{chr_name} -> chain {chain_id} ({len(positions)} beads)")

    # Write PDB
    atom_id = 1
    connects = []

    with open(output_file, "w") as f:
        # Write header
        f.write("REMARK   1 Generated by pyastis\n")
        f.write("REMARK   2 Each bead represents one genomic bin\n")
        f.write("REMARK   3 Different chains represent different chromosomes\n")
        for chain_id, (chr_name, first, last) in chain_bins.items():
            f.write(f"REMARK   4 Chain {chain_id}: {chr_name}, bins {first}-{last}\n")

        prev_atom_id = None
        prev_chain = None

        for i, (_, row) in enumerate(bed_df.iterrows()):
            if not row["has_coords"]:
                continue

            chain_id = chr_to_chain[row["chr"]]
            res_name = row["res_name"]
            x, y, z = coordinates[i]

            # Write ATOM record
            f.write(
                f"ATOM  {atom_id:5d}  CA  {res_name} {chain_id}{i + 1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C\n"
            )

            # Add CONECT record for consecutive beads in same chromosome
            if prev_atom_id is not None and prev_chain == chain_id:
                connects.append((prev_atom_id, atom_id))

            prev_atom_id = atom_id
            prev_chain = chain_id
            atom_id += 1

        # Write CONECT records
        for atom1, atom2 in connects:
            f.write(f"CONECT{atom1:5d}{atom2:5d}\n")
        f.write("END\n")

    _tell(verbose, f"Created multi-chain PDB file: {output_file}")

    return output_file
