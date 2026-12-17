import logging
from pathlib import Path

import iced
import numpy as np
import pandas as pd
from iced import io
from pastis import dispersion
from pastis.optimization import mds, negative_binomial_structure, poisson_structure
from scipy import sparse

from .log import CONTACT_MAP_LINE, FILTERED_LINE

logger = logging.getLogger(__name__)

#: The suffix of each method's refined coordinates, and of every file made from
#: them: <prefix>.nb.txt and <prefix>.nb.pdb, <prefix>.poisson.txt and <prefix>.poisson.pdb.
METHOD_SUFFIXES = {"negative_binomial": "nb", "poisson": "poisson"}


def _tell(verbose: bool, message: str) -> None:
    """Log a step of the work: at INFO when verbose, at DEBUG otherwise."""
    logger.log(logging.INFO if verbose else logging.DEBUG, message)


def load_contact_data(matrix_file: Path, bed_file: Path, verbose: bool = True) -> tuple[sparse.coo_matrix, np.ndarray]:
    """
    Load contact matrix and chromosome lengths from files.

    Args:
        matrix_file: Path to contact matrix file (.txt)
        bed_file: Path to BED file with genomic bins
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        Tuple of (contact matrix as COO sparse matrix, chromosome lengths array)

    Raises:
        FileNotFoundError: If input files don't exist
    """
    # Check inputs
    if not matrix_file.is_file():
        raise FileNotFoundError(f"Matrix file not found: {matrix_file}")  # pragma: no cover
    if not bed_file.is_file():
        raise FileNotFoundError(f"BED file not found: {bed_file}")  # pragma: no cover

    _tell(verbose, f"Loading data from {matrix_file} and {bed_file}")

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

    contacts = round(float(sparse.triu(counts, k=1).sum()))
    _tell(verbose, CONTACT_MAP_LINE.format(bins=counts.shape[0], contacts=contacts))
    logger.debug(f"Matrix shape: {counts.shape}, {counts.nnz} non-zero entries")

    return counts, lengths


def normalize_contacts(
    counts: sparse.coo_matrix,
    percentage_to_filter: float = 0.02,
    max_ice_iter: int = 300,
    verbose: bool = True,
) -> tuple[sparse.coo_matrix, sparse.coo_matrix, np.ndarray]:
    """
    Normalize contact matrix using ICE normalization.

    Args:
        counts: Contact matrix as COO sparse matrix
        percentage_to_filter: Percentage of low-count bins to filter
        max_ice_iter: Maximum iterations for ICE normalization
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        Tuple of (filtered counts, normalized matrix, bias vector)
    """
    _tell(verbose, "Filtering low-count bins and normalizing with ICE...")

    counts_filtered = iced.filter.filter_low_counts(counts, percentage=percentage_to_filter, sparsity=False)
    filtered = int((np.asarray(counts_filtered.sum(axis=0)).ravel() == 0).sum())
    _tell(verbose, FILTERED_LINE.format(filtered=filtered, bins=counts_filtered.shape[0]))
    normed, bias = iced.normalization.ICE_normalization(counts_filtered, max_iter=max_ice_iter, output_bias=True)

    return counts_filtered, normed, bias


def mds_structure(
    normed: sparse.coo_matrix,
    seed: int = 0,
    verbose: bool = True,
) -> np.ndarray:
    """
    Estimate initial 3D structure using MDS (Multidimensional Scaling).

    Args:
        normed: Normalized contact matrix
        seed: Random seed for reproducibility
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        3D coordinates array (n_bins x 3) with MDS estimate
    """
    _tell(verbose, "Computing initial MDS estimate...")

    return mds.estimate_X(normed, random_state=np.random.RandomState(seed))


def refine_structure(
    counts: sparse.coo_matrix,
    coordinates_mds: np.ndarray | None,
    lengths: np.ndarray,
    bias: np.ndarray,
    method: str = "negative_binomial",
    alpha: float = -3,
    beta: float = 1,
    seed: int = 0,
    verbose: bool = True,
) -> np.ndarray:
    """
    Refine 3D structure using negative binomial or Poisson model.

    Args:
        counts: Original contact matrix
        coordinates_mds: Initial MDS coordinates (n_bins x 3)
        lengths: Chromosome lengths
        bias: Bias vector from normalization
        method: Statistical model to use ("negative_binomial" or "poisson")
        alpha: Alpha parameter for statistical model
        beta: Beta parameter for statistical model
        seed: Random seed for reproducibility
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        3D coordinates array (n_bins x 3) refined with statistical model
    """
    _tell(verbose, f"Estimating 3D structure using {method} model...")

    if method == "poisson":
        X_refined = poisson_structure.estimate_X(
            counts.tocoo(),
            alpha,
            beta,
            ini=coordinates_mds.flatten() if coordinates_mds is not None else None,
            bias=bias,
        )

    else:
        disp = dispersion.ExponentialDispersion(degree=0)
        _, mean, variance, weights = dispersion.compute_mean_variance(counts, lengths, bias=bias)
        disp.fit(mean, variance, sample_weights=(weights**0.5))
        X_refined = negative_binomial_structure.estimate_X(
            counts.tocoo(),
            alpha,
            beta,
            ini=coordinates_mds.flatten() if coordinates_mds is not None else None,
            dispersion=disp,
            bias=bias,
            lengths=lengths,
            use_zero_entries=True,
            random_state=np.random.RandomState(seed),
        )

    mask = np.array(counts.sum(axis=0)).flatten().flatten() == 0
    X_refined[mask] = np.nan

    return X_refined


def save_coordinates_to_text(coordinates: np.ndarray, output_file: Path, verbose: bool = True) -> Path:
    """
    Save 3D coordinates to text file.

    Args:
        coordinates: 3D coordinates array (n_bins x 3)
        output_file: Output file path
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        Path to the generated text file
    """
    output_file.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(output_file, coordinates)
    _tell(verbose, f"Saved coordinates to {output_file}")

    return output_file


def build_3d_structure(
    matrix_file: Path,
    bed_file: Path,
    output_prefix: str,
    method: str = "negative_binomial",
    percentage_to_filter: float = 0.02,
    alpha: float = -3,
    beta: float = 1,
    max_ice_iter: int = 300,
    seed: int = 0,
    mds_only: bool = False,
    verbose: bool = True,
) -> tuple[Path, Path | None]:
    """
    Complete pipeline to build 3D genome structure from contact matrix.

    Args:
        matrix_file: Path to contact matrix file
        bed_file: Path to BED file with genomic bins
        output_prefix: Prefix for output files
        method: Model to use ("poisson" or "negative_binomial")
        percentage_to_filter: Percentage of low-count bins to filter
        alpha: Alpha parameter for negative binomial method
        beta: Beta parameter for negative binomial method
        max_ice_iter: Maximum iterations for ICE normalization
        seed: Random seed for reproducibility
        mds_only: If True, use only MDS estimate without negative binomial refinement
        verbose: Whether to log progress at INFO (else at DEBUG)

    Returns:
        Path to the final multi-chain PDB file
    """
    output_file = Path(output_prefix)

    if method not in METHOD_SUFFIXES:
        raise ValueError("Model must be either 'poisson' or 'negative_binomial'")  # pragma: no cover

    counts, lengths = load_contact_data(matrix_file, bed_file, verbose)
    counts_filtered, normed, bias = normalize_contacts(counts, percentage_to_filter, max_ice_iter, verbose)

    coordinates_mds = mds_structure(normed, seed, verbose)
    coordinates_mds_file = output_file.with_suffix(".mds.txt")
    save_coordinates_to_text(coordinates_mds, coordinates_mds_file, verbose)

    if not mds_only:
        coordinates_refined = refine_structure(
            counts_filtered,
            coordinates_mds,
            lengths,
            bias,
            method,
            alpha,
            beta,
            seed,
            verbose,
        )
        coordinates_refined_file = output_file.with_suffix(f".{METHOD_SUFFIXES[method]}.txt")
        save_coordinates_to_text(coordinates_refined, coordinates_refined_file, verbose)
        return coordinates_mds_file, coordinates_refined_file

    return coordinates_mds_file, None
