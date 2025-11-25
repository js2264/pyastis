import numpy as np
import pandas as pd
import pytest
from pathlib import Path
from scipy import sparse
from unittest.mock import patch, MagicMock

from pyastis.pastis3d import (
    load_contact_data,
    build_3d_structure,
    ice_normalization,
    apply_chromosomal_constraints,
    run_optimization
)


class TestLoadContactData:
    """Test contact data loading functionality."""

    def test_load_contact_data_success(self, mock_matrix_file, mock_bed_file):
        """Test successful loading of contact data."""
        with patch('iced.io.load_lengths', return_value=np.array([30000, 20000])):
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
        matrix_with_nan = np.array([
            [100, np.nan, 20],
            [np.nan, 120, 60],
            [20, 60, 110]
        ])
        matrix_file = temp_dir / "matrix_with_nan.txt"
        np.savetxt(matrix_file, matrix_with_nan, delimiter='\t')
        
        with patch('iced.io.load_lengths', return_value=np.array([30000])):
            matrix, lengths = load_contact_data(matrix_file, mock_bed_file, verbose=False)
            
            # Convert to dense to check NaN handling
            dense_matrix = matrix.toarray()
            assert not np.isnan(dense_matrix).any()  # All NaNs should be converted to 0


class TestICENormalization:
    """Test ICE normalization functionality."""

    def test_ice_normalization_basic(self, mock_contact_matrix):
        """Test basic ICE normalization."""
        normalized = ice_normalization(mock_contact_matrix, verbose=False)
        
        assert normalized.shape == mock_contact_matrix.shape
        assert not np.isnan(normalized).any()
        assert normalized.dtype == np.float64

    def test_ice_normalization_with_zeros(self):
        """Test ICE normalization with zero rows/columns."""
        # Matrix with zero row/column
        matrix = np.array([
            [100, 50, 0],
            [50, 120, 0],
            [0, 0, 0]
        ], dtype=float)
        
        normalized = ice_normalization(matrix, verbose=False)
        assert normalized.shape == matrix.shape

    @patch('iced.normalization.ICE_normalization')
    def test_ice_normalization_calls_iced(self, mock_ice, mock_contact_matrix):
        """Test that ICE normalization calls the iced library correctly."""
        mock_ice.return_value = (mock_contact_matrix, np.ones(5))
        
        result = ice_normalization(mock_contact_matrix, verbose=False)
        
        mock_ice.assert_called_once()
        assert np.array_equal(result, mock_contact_matrix)


class TestBuild3DStructure:
    """Test 3D structure building functionality."""

    def test_build_3d_structure_mds_only(self, mock_contact_matrix):
        """Test MDS-only 3D structure building."""
        coords = build_3d_structure(
            mock_contact_matrix, 
            mds_only=True, 
            seed=42, 
            verbose=False
        )
        
        assert coords.shape == (5, 3)  # 5 bins, 3D coordinates
        assert coords.dtype == np.float64
        assert not np.isnan(coords).any()

    def test_build_3d_structure_with_optimization(self, mock_contact_matrix):
        """Test 3D structure building with optimization."""
        with patch('pyastis.pastis3d.run_optimization') as mock_opt:
            mock_opt.return_value = np.random.rand(5, 3)
            
            coords = build_3d_structure(
                mock_contact_matrix,
                mds_only=False,
                optimization='nb',
                seed=42,
                verbose=False
            )
            
            assert coords.shape == (5, 3)
            mock_opt.assert_called_once()

    def test_build_3d_structure_reproducible(self, mock_contact_matrix):
        """Test that results are reproducible with same seed."""
        coords1 = build_3d_structure(mock_contact_matrix, seed=42, mds_only=True, verbose=False)
        coords2 = build_3d_structure(mock_contact_matrix, seed=42, mds_only=True, verbose=False)
        
        np.testing.assert_array_almost_equal(coords1, coords2)

    def test_build_3d_structure_different_seeds(self, mock_contact_matrix):
        """Test that different seeds produce different results."""
        coords1 = build_3d_structure(mock_contact_matrix, seed=42, mds_only=True, verbose=False)
        coords2 = build_3d_structure(mock_contact_matrix, seed=123, mds_only=True, verbose=False)
        
        # Results should be different (with high probability)
        assert not np.allclose(coords1, coords2, atol=1e-10)


class TestChromosomalConstraints:
    """Test chromosomal constraint application."""

    def test_apply_chromosomal_constraints_basic(self, mock_coordinates):
        """Test basic chromosomal constraint application."""
        lengths = np.array([3, 2])  # First 3 beads chr1, next 2 beads chr2
        
        constrained_coords = apply_chromosomal_constraints(
            mock_coordinates, lengths, verbose=False
        )
        
        assert constrained_coords.shape == mock_coordinates.shape
        assert not np.isnan(constrained_coords).any()

    def test_apply_chromosomal_constraints_single_chromosome(self, mock_coordinates):
        """Test constraints with single chromosome."""
        lengths = np.array([5])  # All beads in one chromosome
        
        constrained_coords = apply_chromosomal_constraints(
            mock_coordinates, lengths, verbose=False
        )
        
        assert constrained_coords.shape == mock_coordinates.shape


class TestRunOptimization:
    """Test optimization functionality."""

    @patch('pastis.optimization.negative_binomial_structure')
    def test_run_optimization_nb(self, mock_nb_opt, mock_contact_matrix, mock_coordinates):
        """Test negative binomial optimization."""
        mock_nb_opt.return_value = mock_coordinates
        
        result = run_optimization(
            mock_contact_matrix,
            mock_coordinates,
            method='nb',
            verbose=False
        )
        
        mock_nb_opt.assert_called_once()
        assert np.array_equal(result, mock_coordinates)

    @patch('pastis.optimization.poisson_structure')
    def test_run_optimization_poisson(self, mock_poisson_opt, mock_contact_matrix, mock_coordinates):
        """Test Poisson optimization."""
        mock_poisson_opt.return_value = mock_coordinates
        
        result = run_optimization(
            mock_contact_matrix,
            mock_coordinates,
            method='poisson',
            verbose=False
        )
        
        mock_poisson_opt.assert_called_once()
        assert np.array_equal(result, mock_coordinates)

    def test_run_optimization_invalid_method(self, mock_contact_matrix, mock_coordinates):
        """Test optimization with invalid method."""
        with pytest.raises(ValueError, match="Unknown optimization method"):
            run_optimization(
                mock_contact_matrix,
                mock_coordinates,
                method='invalid_method'
            )


class TestIntegrationPastis3D:
    """Integration tests for pastis3d module."""

    def test_full_workflow_mds_only(self, mock_matrix_file, mock_bed_file):
        """Test complete workflow with MDS only."""
        with patch('iced.io.load_lengths', return_value=np.array([30000, 20000])):
            # Load data
            matrix, lengths = load_contact_data(mock_matrix_file, mock_bed_file, verbose=False)
            
            # Normalize
            normalized = ice_normalization(matrix.toarray(), verbose=False)
            
            # Build structure
            coords = build_3d_structure(normalized, mds_only=True, seed=42, verbose=False)
            
            assert coords.shape[1] == 3  # 3D coordinates
            assert coords.shape[0] == normalized.shape[0]  # Same number of bins

    def test_full_workflow_with_constraints(self, mock_matrix_file, mock_bed_file):
        """Test complete workflow with chromosomal constraints."""
        with patch('iced.io.load_lengths', return_value=np.array([30000, 20000])):
            # Load data
            matrix, lengths = load_contact_data(mock_matrix_file, mock_bed_file, verbose=False)
            
            # Normalize
            normalized = ice_normalization(matrix.toarray(), verbose=False)
            
            # Build structure
            coords = build_3d_structure(normalized, mds_only=True, seed=42, verbose=False)
            
            # Apply constraints
            constrained = apply_chromosomal_constraints(coords, lengths, verbose=False)
            
            assert constrained.shape == coords.shape
            assert not np.isnan(constrained).any()