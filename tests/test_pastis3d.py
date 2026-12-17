from pathlib import PosixPath
from unittest.mock import patch

import numpy as np
import pytest
from scipy import sparse

from pyastis.pastis3d import build_3d_structure, load_contact_data, normalize_contacts


class TestLoadContactData:
    """Test contact data loading functionality."""

    def test_load_contact_data_success(self, mock_matrix_file, mock_bed_file):
        """Test successful loading of contact data."""
        with patch("iced.io.load_lengths", return_value=np.array([30000, 20000])):
            matrix, lengths = load_contact_data(mock_matrix_file, mock_bed_file, verbose=False)

            assert isinstance(matrix, sparse.coo_matrix)
            assert matrix.shape[0] == matrix.shape[1]  # Square matrix
            assert len(lengths) == 2  # Two chromosomes
            assert np.array_equal(lengths, [30000, 20000])

    def test_load_contact_data_missing_matrix(self, mock_bed_file, temp_dir):
        """Test error when matrix file is missing."""
        missing_matrix = temp_dir / "nonexistent_matrix.txt"

        with pytest.raises(FileNotFoundError, match="Matrix file not found"):
            load_contact_data(missing_matrix, mock_bed_file)

    def test_load_contact_data_missing_bed(self, mock_matrix_file, temp_dir):
        """Test error when BED file is missing."""
        missing_bed = temp_dir / "nonexistent.bed"

        with pytest.raises(FileNotFoundError, match="BED file not found"):
            load_contact_data(mock_matrix_file, missing_bed)

    def test_load_contact_data_handles_nan(self, temp_dir, mock_bed_file):
        """Test that NaN values in matrix are handled correctly."""
        # Create matrix with NaN values
        matrix_with_nan = np.array([[100, np.nan, 20], [np.nan, 120, 60], [20, 60, 110]])
        matrix_file = temp_dir / "matrix_with_nan.txt"
        np.savetxt(matrix_file, matrix_with_nan, delimiter="\t")

        with patch("iced.io.load_lengths", return_value=np.array([30000])):
            matrix, _ = load_contact_data(matrix_file, mock_bed_file, verbose=False)

            # Convert to dense to check NaN handling
            dense_matrix = matrix.toarray()
            assert not np.isnan(dense_matrix).any()  # All NaNs should be converted to 0


class TestICENormalization:
    """Test ICE normalization functionality."""

    def test_ice_normalization_basic(self, mock_contact_matrix):
        """Test basic ICE normalization."""
        normalized, normed, bias = normalize_contacts(mock_contact_matrix, verbose=False)
        assert normalized.shape == mock_contact_matrix.shape
        assert len(normed) == mock_contact_matrix.shape[0]
        assert len(bias) == mock_contact_matrix.shape[0]
        assert not np.isnan(normalized).any()
        assert normalized.dtype == np.float64

    def test_ice_normalization_with_zeros(self):
        """Test ICE normalization with zero rows/columns."""
        matrix = np.array([[100, 50, 0], [50, 120, 0], [0, 0, 0]], dtype=float)
        normalized, _, _ = normalize_contacts(matrix, verbose=False)
        assert normalized.shape == matrix.shape

    @patch("iced.normalization.ICE_normalization")
    def test_ice_normalization_calls_iced(self, mock_ice, mock_contact_matrix):
        """Test that ICE normalization calls the iced library correctly."""
        mock_ice.return_value = (mock_contact_matrix, np.ones(5))
        normalized, _normed, _bias = normalize_contacts(mock_contact_matrix, verbose=False)
        mock_ice.assert_called_once()
        assert np.array_equal(normalized, mock_contact_matrix)


class TestBuild3DStructure:
    """Test 3D structure building functionality."""

    def test_build_3d_structure_mds_only(self, mock_matrix_file, mock_bed_file, temp_dir):
        """Test MDS-only 3D structure building."""
        coords, _ = build_3d_structure(
            mock_matrix_file, mock_bed_file, str(temp_dir / "out"), mds_only=True, seed=42, verbose=False
        )
        assert isinstance(coords, PosixPath)

    def test_build_3d_structure_with_optimization(self, mock_matrix_file, mock_bed_file, temp_dir):
        """Test 3D structure building with optimization."""
        coords, coords2 = build_3d_structure(
            mock_matrix_file,
            mock_bed_file,
            str(temp_dir / "out"),
            mds_only=False,
            method="negative_binomial",
            seed=42,
            verbose=False,
        )
        assert isinstance(coords, PosixPath)
        assert isinstance(coords2, PosixPath)

    def test_build_3d_structure_with_optimization2(self, mock_matrix_file, mock_bed_file, temp_dir):
        """Test 3D structure building with optimization."""
        coords, coords2 = build_3d_structure(
            mock_matrix_file, mock_bed_file, str(temp_dir / "out"), mds_only=False, method="poisson", seed=42, verbose=False
        )
        assert isinstance(coords, PosixPath)
        assert isinstance(coords2, PosixPath)
