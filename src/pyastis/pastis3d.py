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
from pyastis.utils import mark_telomeres
from pyastis.utils import coordinates_to_pdb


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
) -> Tuple[sparse.coo_matrix, sparse.coo_matrix, np.ndarray]:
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

    return counts_filtered, normed, bias


def estimate_mds_structure(
    counts: sparse.coo_matrix,
    normed: sparse.coo_matrix,
    seed: int = 0,
    verbose: bool = True,
) -> np.ndarray:
    """
    Estimate initial 3D structure using MDS (Multidimensional Scaling).

    Args:
        counts: Original contact matrix
        normed: Normalized contact matrix
        seed: Random seed for reproducibility
        verbose: Whether to print progress messages

    Returns:
        3D coordinates array (n_bins x 3) with MDS estimate
    """
    # Initialize random state
    random_state = np.random.RandomState(seed)

    # Estimate initial structure using MDS
    if verbose:
        print("Computing initial MDS estimate...")

    X_mds = mds.estimate_X(normed, random_state=random_state)

    return X_mds


def NB_refine(
    counts: sparse.coo_matrix,
    mds_coordinates: np.ndarray | None,
    lengths: np.ndarray,
    bias: np.ndarray,
    alpha: float = -3,
    beta: float = 1,
    verbose: bool = True,
) -> np.ndarray:
    """
    Refine 3D structure using negative binomial model.

    Args:
        counts: Original contact matrix
        mds_coordinates: Initial MDS coordinates (n_bins x 3)
        lengths: Chromosome lengths
        bias: Bias vector from normalization
        alpha: Alpha parameter for negative binomial model
        beta: Beta parameter for negative binomial model
        verbose: Whether to print progress messages

    Returns:
        3D coordinates array (n_bins x 3) refined with negative binomial model
    """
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
    if mds_coordinates is not None:
        ini = mds_coordinates.flatten()
    else:
        ini = None

    X_nb = negative_binomial_structure.estimate_X(
        counts_coo,
        alpha,
        beta,
        bias=bias,
        lengths=lengths,
        dispersion=dispersion_,
        use_zero_entries=True,
        ini=ini,
    )

    # Remove beads that were not inferred (have no contacts)
    mask = (
        np.array(counts.sum(axis=0)).flatten() + np.array(counts.sum(axis=1)).flatten()
        == 0
    )
    mask = mask.flatten()
    X_nb_mask = X_nb.copy()
    X_nb_mask[mask] = np.nan

    return X_nb_mask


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
    txt_output = str(output_file)
    np.savetxt(txt_output, coordinates)
    if verbose:
        print(f"Saved coordinates to {txt_output}")

    return Path(txt_output)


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
) -> tuple[Path, Optional[Path]]:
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
    counts_filtered, normed, bias = normalize_contacts(
        counts, percentage_to_filter, max_ice_iter, verbose
    )

    # Estimate initial MDS structure
    coordinates_mds = estimate_mds_structure(counts_filtered, normed, seed, verbose)
    coordinates_mds_file = output_file.with_suffix(".mds.txt")
    save_coordinates_to_text(coordinates_mds, coordinates_mds_file, verbose)

    # Refine with negative binomial model
    if not mds_only:
        coordinates_nb = NB_refine(
            counts_filtered, coordinates_mds, lengths, bias, alpha, beta, verbose
        )
        coordinates_nb_file = output_file.with_suffix(".nb.txt")
        save_coordinates_to_text(coordinates_nb, coordinates_nb_file, verbose)
        return coordinates_mds_file, coordinates_nb_file
    else:
        return coordinates_mds_file, None
