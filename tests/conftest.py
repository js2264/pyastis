import shutil
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from scipy import sparse


@pytest.fixture
def toy_data_dir() -> Path:
    """Path to test datasets in repo root data/ directory."""
    return Path(__file__).resolve().parent.parent / "data"


@pytest.fixture
def toy_cool_file(toy_data_dir) -> Path:
    """Path to example .cool file for testing."""
    return toy_data_dir / "7E45DD.cool"


@pytest.fixture
def toy_mcool_file(toy_data_dir) -> Path:
    """Path to example .mcool file for testing."""
    return toy_data_dir / "7E45DD.mcool"


@pytest.fixture
def toy_matrix_file(toy_data_dir) -> Path:
    """Path to example matrix file for testing."""
    return toy_data_dir / "pre.matrix.txt"


@pytest.fixture
def toy_bins_file(toy_data_dir) -> Path:
    """Path to example BED file for testing."""
    return toy_data_dir / "pre.bins.bed"


@pytest.fixture
def toy_3D_mds(toy_data_dir) -> Path:
    """Path to 3D coordinates for MDS estimate, for testing."""
    return toy_data_dir / "out.mds.txt"


@pytest.fixture
def toy_3D_poisson(toy_data_dir) -> Path:
    """Path to 3D coordinates for Poisson modeled 3D structure, for testing."""
    return toy_data_dir / "out.poisson.txt"


@pytest.fixture
def toy_3D_nb(toy_data_dir) -> Path:
    """Path to 3D coordinates for NB modeled 3D structure, for testing."""
    return toy_data_dir / "out.nb.txt"


@pytest.fixture
def temp_dir():
    """Create a temporary directory for test outputs."""
    temp_dir = tempfile.mkdtemp()
    yield Path(temp_dir)
    shutil.rmtree(temp_dir)


@pytest.fixture
def cli_runner():
    """Click CLI test runner."""
    return CliRunner()


@pytest.fixture
def mock_contact_matrix():
    """Create a small mock contact matrix for testing."""
    # 5x5 symmetric contact matrix
    matrix = np.array(
        [[100, 50, 20, 10, 5], [50, 120, 60, 25, 12], [20, 60, 110, 55, 20], [10, 25, 55, 130, 65], [5, 12, 20, 65, 140]]
    )
    return matrix.astype(float)


@pytest.fixture
def mock_sparse_matrix(mock_contact_matrix):
    """Convert mock matrix to sparse COO format."""
    return sparse.coo_matrix(mock_contact_matrix)


@pytest.fixture
def mock_bed_df():
    """Create a mock BED DataFrame for testing."""
    return pd.DataFrame(
        {
            "chr": ["chr1", "chr1", "chr1", "chr2", "chr2"],
            "start": [0, 10000, 20000, 0, 10000],
            "stop": [10000, 20000, 30000, 10000, 20000],
        }
    )


@pytest.fixture
def mock_bed_file(temp_dir, mock_bed_df):
    """Create a temporary BED file for testing."""
    bed_file = temp_dir / "test.bed"
    mock_bed_df.to_csv(bed_file, sep="\t", header=False, index=False)
    return bed_file


@pytest.fixture
def mock_matrix_file(temp_dir, mock_contact_matrix):
    """Create a temporary matrix file for testing."""
    matrix_file = temp_dir / "test_matrix.txt"
    np.savetxt(matrix_file, mock_contact_matrix, delimiter="\t")
    return matrix_file


@pytest.fixture
def mock_coordinates():
    """Create mock 3D coordinates for testing."""
    return np.array([[0.0, 0.0, 0.0], [1.5, 0.5, 0.2], [2.8, 1.1, 0.8], [4.2, 1.8, 1.5], [5.5, 2.5, 2.1]])


@pytest.fixture
def mock_annotation_bed(temp_dir):
    """Create a mock annotation BED file for testing."""
    annot_df = pd.DataFrame(
        {
            "chr": ["chrXVI", "chrXVI", "chrXVI"],
            "start": [5000, 15000, 2000],
            "end": [8000, 25000, 8000],
            "name": ["feature1", "feature2", "feature3"],
        }
    )
    annot_file = temp_dir / "annotations.bed"
    annot_df.to_csv(annot_file, sep="\t", header=False, index=False)
    return annot_file
