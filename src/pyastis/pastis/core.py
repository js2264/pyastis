"""Core functions for 3D genome structure inference using Pastis-NB."""

import numpy as np
import pandas as pd
from pathlib import Path
from scipy import sparse
from typing import Tuple, Optional

import iced
from iced import io
from pastis.optimization import mds
from pastis import dispersion
from pastis.optimization import negative_binomial_structure
from pastis.io.write_struct.pdb import writePDB


def load_contact_data(
    matrix_file: Path, bed_file: Path, verbose: bool = True
) -> Tuple[sparse.coo_matrix, np.ndarray]:
    """
    Load contact matrix and chromosome lengths from files.

    Args:
        matrix_file: Path to contact matrix file (.txt)
        bed_file: Path to BED file with genomic bins
        verbose: Whether to print progress messages

    Returns:
        Tuple of (contact matrix as COO sparse matrix, chromosome lengths array)

    Raises:
        FileNotFoundError: If input files don't exist
    """
    # Check inputs
    if not matrix_file.is_file():
        raise FileNotFoundError(f"Matrix file not found: {matrix_file}")
    if not bed_file.is_file():
        raise FileNotFoundError(f"BED file not found: {bed_file}")

    if verbose:
        print(f"Loading data from {matrix_file} and {bed_file}")

    # Load chromosome lengths
    lengths = io.load_lengths(str(bed_file))

    # Load contact matrix
    counts_maps = pd.read_csv(matrix_file, sep="\t", header=None)
    counts_maps = counts_maps.values
    counts_maps = counts_maps.astype("double")
    counts_maps[np.isnan(counts_maps)] = 0

    # Convert to sparse COO matrix
    counts = sparse.coo_matrix(counts_maps)
    counts.setdiag(0)
    counts.eliminate_zeros()
    counts = counts.tocoo()

    if verbose:
        print(f"Matrix shape: {counts.shape}")
        print(f"Number of non-zero entries: {counts.nnz}")

    return counts, lengths


def normalize_contacts(
    counts: sparse.coo_matrix,
    percentage_to_filter: float = 0.02,
    max_ice_iter: int = 300,
    verbose: bool = True,
) -> Tuple[sparse.coo_matrix, np.ndarray]:
    """
    Normalize contact matrix using ICE normalization.

    Args:
        counts: Contact matrix as COO sparse matrix
        percentage_to_filter: Percentage of low-count bins to filter
        max_ice_iter: Maximum iterations for ICE normalization
        verbose: Whether to print progress messages

    Returns:
        Tuple of (normalized matrix, bias vector)
    """
    if verbose:
        print("Filtering low-count bins and normalizing with ICE...")

    # Filter low-count bins
    counts_filtered = iced.filter.filter_low_counts(
        counts, percentage=percentage_to_filter, sparsity=False
    )

    # ICE normalization
    normed, bias = iced.normalization.ICE_normalization(
        counts_filtered, max_iter=max_ice_iter, output_bias=True
    )

    return normed, bias


def estimate_structure(
    counts: sparse.coo_matrix,
    normed: sparse.coo_matrix,
    lengths: np.ndarray,
    bias: np.ndarray,
    alpha: float = -3,
    beta: float = 1,
    seed: int = 0,
    mds_only: bool = False,
    verbose: bool = True,
) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """
    Estimate 3D structure using MDS and optionally negative binomial refinement.

    Args:
        counts: Original contact matrix
        normed: Normalized contact matrix
        lengths: Chromosome lengths
        bias: Bias vector from normalization
        alpha: Alpha parameter for negative binomial model
        beta: Beta parameter for negative binomial model
        seed: Random seed for reproducibility
        mds_only: If True, return only MDS estimate without negative binomial refinement
        verbose: Whether to print progress messages

    Returns:
        3D coordinates array (n_bins x 3)
    """
    # Initialize random state
    random_state = np.random.RandomState(seed)

    # Estimate initial structure using MDS
    if verbose:
        print("Computing initial MDS estimate...")

    X_mds = mds.estimate_X(normed, random_state=random_state)

    # Remove beads that were not inferred (have no contacts)
    mask = (
        np.array(counts.sum(axis=0)).flatten() + np.array(counts.sum(axis=1)).flatten()
        == 0
    )
    mask = mask.flatten()
    X_mds_mask = X_mds.copy()
    X_mds_mask[mask] = np.nan

    # If MDS-only mode, skip negative binomial refinement
    if not mds_only:
        # Estimate constant dispersion parameters
        if verbose:
            print("Estimating dispersion parameters...")

        dispersion_ = dispersion.ExponentialDispersion(degree=0)
        _, mean, variance, weights = dispersion.compute_mean_variance(
            counts, lengths, bias=bias
        )
        dispersion_.fit(mean, variance, sample_weights=(weights**0.5))

        # Perform negative binomial 3D structure inference
        if verbose:
            print("Estimating 3D structure using negative binomial model...")

        counts_coo = counts.tocoo()
        X_nb = negative_binomial_structure.estimate_X(
            counts_coo,
            alpha,
            beta,
            bias=bias,
            lengths=lengths,
            dispersion=dispersion_,
            use_zero_entries=True,
            ini=X_mds.flatten(),
        )

        # Remove beads that were not inferred (have no contacts)
        mask = (
            np.array(counts.sum(axis=0)).flatten()
            + np.array(counts.sum(axis=1)).flatten()
            == 0
        )
        mask = mask.flatten()
        X_nb_mask = X_nb.copy()
        X_nb_mask[mask] = np.nan
    else:
        X_nb_mask = None

    return X_mds_mask, X_nb_mask


def save_coordinates_to_text(
    coordinates: np.ndarray, output_file: Path, verbose: bool = True
) -> Path:
    """
    Save 3D coordinates to text file only.

    Args:
        coordinates: 3D coordinates array (n_bins x 3)
        output_file: Output file path (without extension)
        verbose: Whether to print progress messages

    Returns:
        Path to the generated text file
    """
    # Ensure output directory exists
    output_file.parent.mkdir(parents=True, exist_ok=True)

    # Save coordinates to text file
    txt_output = str(output_file) + ".txt"
    np.savetxt(txt_output, coordinates)
    if verbose:
        print(f"Saved coordinates to {txt_output}")

    return Path(txt_output)


def mark_telomeres(
    bed_file: Path,
    verbose: bool = True,
) -> Tuple[np.ndarray, pd.DataFrame]:
    """
    Add synthetic telomere beads at the ends of each chromosome.

    Args:
        bed_file: BED file with genomic bins
        verbose: Whether to print progress messages

    Returns:
        BED DataFrame with an additional 'is_telomere' column
    """
    if verbose:
        print("\nAdding telomere beads...")

    # Parse BED file
    bed_df = pd.read_csv(
        bed_file, sep="\t", header=None, names=["chr", "start", "stop"]
    )

    # Add telomere column
    bed_df["is_telomere"] = False

    # Mark first and last bead of each chromosome as telomere
    for chr_name in bed_df["chr"].unique():
        chr_mask = bed_df["chr"] == chr_name
        chr_indices = bed_df[chr_mask].index.tolist()

        if len(chr_indices) > 0:
            bed_df.loc[chr_indices[0], "is_telomere"] = True  # First
            bed_df.loc[chr_indices[-1], "is_telomere"] = True  # Last

    if verbose:
        n_telomeres = bed_df["is_telomere"].sum()
        print(
            f"Marked {n_telomeres} telomere beads (first and last of each chromosome)"
        )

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
        verbose: Whether to print progress messages

    Returns:
        Path to the created PDB file
    """
    # Ensure output directory exists
    output_file.parent.mkdir(parents=True, exist_ok=True)

    if len(coordinates) != len(bed_df):
        raise ValueError("Mismatch between coordinates and BED file")

    # Prepare data
    bed_df = bed_df.copy()

    # Check coordinates validity
    bed_df["has_coords"] = ~(np.abs(coordinates) > 999).any(axis=1) & ~np.isnan(
        coordinates
    ).any(axis=1)

    # Create chain IDs (A-Z, a-z)
    chrs = list(bed_df["chr"].unique())
    chain_map = {
        chr_name: chr(65 + i) if i < 26 else chr(97 + i - 26)
        for i, chr_name in enumerate(chrs)
    }
    bed_df["chain_id"] = bed_df["chr"].map(chain_map)

    # Position within chromosome
    bed_df["chr_position"] = bed_df.groupby("chr").cumcount()

    if verbose:
        for chr_name, chain_id in chain_map.items():
            chr_data = bed_df[bed_df["chr"] == chr_name]
            tel_count = chr_data["is_telomere"].sum()
            print(
                f"  {chr_name} -> {chain_id} ({len(chr_data)} beads, {tel_count} telomeres)"
            )

    # Write PDB
    atom_serial_map = {}
    serial = 1
    current_chain = None

    with open(output_file, "w") as f:
        # ATOM records
        for idx, row in bed_df[bed_df["has_coords"]].iterrows():
            if current_chain != row["chain_id"]:
                if current_chain is not None:
                    f.write("TER\n")
                current_chain = row["chain_id"]

            atom_serial_map[idx] = serial
            x, y, z = coordinates[idx]
            res_name = "TEL" if row["is_telomere"] else "BED"

            f.write(
                f"ATOM  {serial:>5d}  CA  {res_name} {row['chain_id']}{int(row['chr_position']):>4d}    "
                f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00 20.00           C  \n"
            )
            serial += 1

        f.write("TER\n")

        # CONECT records
        for chr_name in chrs:
            chr_mask = bed_df["chr"] == chr_name
            chr_indices = bed_df[chr_mask & bed_df["has_coords"]].index.tolist()

            for idx1, idx2 in zip(chr_indices[:-1], chr_indices[1:]):
                f.write(
                    f"CONECT{atom_serial_map[idx1]:>5d}{atom_serial_map[idx2]:>5d}\n"
                )

            if verbose:
                print(f"  {chr_name}: {len(chr_indices)-1} bonds")

        f.write("END\n")

    if verbose:
        print(f"Created multi-chain PDB file: {output_file}")

    return output_file


def build_3d_structure(
    matrix_file: Path,
    bed_file: Path,
    output_prefix: str,
    percentage_to_filter: float = 0.02,
    alpha: float = -3,
    beta: float = 1,
    max_ice_iter: int = 300,
    seed: int = 0,
    mds_only: bool = False,
    verbose: bool = True,
) -> np.ndarray:
    """
    Complete pipeline to build 3D genome structure from contact matrix.

    Args:
        matrix_file: Path to contact matrix file
        bed_file: Path to BED file with genomic bins
        output_prefix: Prefix for output files
        percentage_to_filter: Percentage of low-count bins to filter
        alpha: Alpha parameter for negative binomial model
        beta: Beta parameter for negative binomial model
        max_ice_iter: Maximum iterations for ICE normalization
        seed: Random seed for reproducibility
        mds_only: If True, use only MDS estimate without negative binomial refinement
        verbose: Whether to print progress messages

    Returns:
        Path to the final multi-chain PDB file
    """
    output_file = Path(output_prefix)

    # Load contact data
    counts, lengths = load_contact_data(matrix_file, bed_file, verbose)

    # Normalize contacts
    normed, bias = normalize_contacts(
        counts, percentage_to_filter, max_ice_iter, verbose
    )

    # Estimate 3D structure
    coordinates = estimate_structure(
        counts, normed, lengths, bias, alpha, beta, seed, mds_only, verbose
    )

    # Save coordinates to text file
    coordinates_mds = coordinates[0]
    coordinates_nb = coordinates[1]
    coordinates_mds_file = output_file.with_suffix(".mds.txt")
    save_coordinates_to_text(coordinates_mds, coordinates_mds_file, verbose)
    if not mds_only:
        coordinates_nb_file = output_file.with_suffix(".nb.txt")
        save_coordinates_to_text(coordinates_nb, coordinates_nb_file, verbose)
        return coordinates_nb
    else:
        return coordinates_mds
