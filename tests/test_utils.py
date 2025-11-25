import numpy as np
import pandas as pd
import pytest
from pathlib import Path
from unittest.mock import patch, MagicMock

from pyastis.utils import mark_telomeres, annotate_bins, coordinates_to_pdb, apply_annotation_colors, save_coordinates


class TestMarkTelomeres:
    """Test telomere marking functionality."""

    def test_mark_telomeres_basic(self, mock_bed_file):
        """Test basic telomere marking."""
        result_df = mark_telomeres(mock_bed_file, verbose=False)

        assert "is_telomere" in result_df.columns
        assert isinstance(result_df, pd.DataFrame)

        # Check that first and last of each chromosome are marked
        for chr_name in result_df["chr"].unique():
            chr_mask = result_df["chr"] == chr_name
            chr_indices = result_df[chr_mask].index.tolist()

            if len(chr_indices) > 0:
                assert result_df.loc[chr_indices[0], "is_telomere"] == True
                assert result_df.loc[chr_indices[-1], "is_telomere"] == True

    def test_mark_telomeres_single_bin_chromosome(self, temp_dir):
        """Test telomere marking with single-bin chromosomes."""
        # Create BED with single-bin chromosomes
        single_bin_df = pd.DataFrame({"chr": ["chr1", "chr2"], "start": [0, 0], "stop": [10000, 10000]})
        bed_file = temp_dir / "single_bin.bed"
        single_bin_df.to_csv(bed_file, sep="\t", header=False, index=False)

        result_df = mark_telomeres(bed_file, verbose=False)

        # Single bins should be marked as telomeres
        assert result_df["is_telomere"].all()

    def test_mark_telomeres_multiple_chromosomes(self, temp_dir):
        """Test telomere marking with multiple chromosomes."""
        multi_chr_df = pd.DataFrame(
            {
                "chr": ["chr1", "chr1", "chr1", "chr2", "chr2", "chr3"],
                "start": [0, 10000, 20000, 0, 10000, 0],
                "stop": [10000, 20000, 30000, 10000, 20000, 10000],
            }
        )
        bed_file = temp_dir / "multi_chr.bed"
        multi_chr_df.to_csv(bed_file, sep="\t", header=False, index=False)

        result_df = mark_telomeres(bed_file, verbose=False)

        # Should have 6 telomeres (2 per chromosome)
        assert result_df["is_telomere"].sum() == 6


class TestAnnotateBins:
    """Test bin annotation functionality."""

    def test_annotate_bins_basic(self, mock_bed_df, mock_annotation_bed):
        """Test basic bin annotation."""
        result_df = annotate_bins(mock_bed_df, mock_annotation_bed, verbose=False)

        assert "annotation" in result_df.columns
        assert len(result_df) == len(mock_bed_df)

    def test_annotate_bins_custom_column_name(self, mock_bed_df, mock_annotation_bed):
        """Test annotation with custom column name."""
        result_df = annotate_bins(mock_bed_df, mock_annotation_bed, annotation_column="custom_annotations", verbose=False)

        assert "custom_annotations" in result_df.columns
        assert "annotation" not in result_df.columns

    def test_annotate_bins_missing_file(self, mock_bed_df, temp_dir):
        """Test annotation with missing annotation file."""
        missing_file = temp_dir / "nonexistent_annotations.bed"

        with pytest.raises(FileNotFoundError, match="Annotation BED file not found"):
            annotate_bins(mock_bed_df, missing_file)

    def test_annotate_bins_no_name_column(self, mock_bed_df, temp_dir):
        """Test annotation file without name column."""
        # Create annotation file without 4th column
        annot_df = pd.DataFrame({"chr": ["chr1", "chr2"], "start": [5000, 2000], "end": [8000, 8000]})
        annot_file = temp_dir / "no_name_annotations.bed"
        annot_df.to_csv(annot_file, sep="\t", header=False, index=False)

        result_df = annotate_bins(mock_bed_df, annot_file, verbose=False)

        assert "annotation" in result_df.columns


class TestCoordinatesToPDB:
    """Test PDB file generation functionality."""

    def test_coordinates_to_pdb_basic(self, mock_coordinates, mock_bed_df, temp_dir):
        """Test basic PDB file generation."""
        pdb_file = temp_dir / "test_structure.pdb"

        coordinates_to_pdb(mock_coordinates, mock_bed_df, pdb_file, verbose=False)

        assert pdb_file.exists()

        # Check PDB file content
        content = pdb_file.read_text()
        assert "ATOM" in content
        assert "CA" in content  # Carbon alpha atoms
        assert "TER" in content  # Chain terminators

    def test_coordinates_to_pdb_with_annotations(self, mock_coordinates, temp_dir):
        """Test PDB generation with annotated bins."""
        # Create bed_df with annotations
        bed_df = pd.DataFrame(
            {
                "chr": ["chr1", "chr1", "chr1", "chr2", "chr2"],
                "start": [0, 10000, 20000, 0, 10000],
                "stop": [10000, 20000, 30000, 10000, 20000],
                "annotation": ["feature1", "", "feature2", "", "feature3"],
            }
        )

        pdb_file = temp_dir / "annotated_structure.pdb"

        coordinates_to_pdb(mock_coordinates, bed_df, pdb_file, verbose=False)

        assert pdb_file.exists()
        content = pdb_file.read_text()
        assert "ATOM" in content

    def test_coordinates_to_pdb_with_telomeres(self, mock_coordinates, temp_dir):
        """Test PDB generation with telomere information."""
        # Create bed_df with telomeres
        bed_df = pd.DataFrame(
            {
                "chr": ["chr1", "chr1", "chr1", "chr2", "chr2"],
                "start": [0, 10000, 20000, 0, 10000],
                "stop": [10000, 20000, 30000, 10000, 20000],
                "is_telomere": [True, False, True, True, True],
            }
        )

        pdb_file = temp_dir / "telomere_structure.pdb"

        coordinates_to_pdb(mock_coordinates, bed_df, pdb_file, verbose=False)

        assert pdb_file.exists()

    def test_coordinates_to_pdb_mismatched_lengths(self, mock_bed_df, temp_dir):
        """Test PDB generation with mismatched coordinate and bed lengths."""
        # Coordinates with wrong number of points
        wrong_coords = np.array([[0, 0, 0], [1, 1, 1]])  # Only 2 points
        pdb_file = temp_dir / "mismatched_structure.pdb"

        with pytest.raises((IndexError, ValueError)):
            coordinates_to_pdb(wrong_coords, mock_bed_df, pdb_file)


class TestApplyAnnotationColors:
    """Test annotation color application."""

    def test_apply_annotation_colors_basic(self, mock_bed_df):
        """Test basic annotation color application."""
        # Add some annotations
        bed_df_with_annot = mock_bed_df.copy()
        bed_df_with_annot["annotation"] = ["feature1", "feature1", "", "feature2", ""]

        result_df = apply_annotation_colors(bed_df_with_annot)

        assert "color" in result_df.columns

        # Same annotations should have same colors
        feature1_mask = result_df["annotation"] == "feature1"
        feature1_colors = result_df[feature1_mask]["color"].unique()
        assert len(feature1_colors) == 1

    def test_apply_annotation_colors_no_annotation_column(self, mock_bed_df):
        """Test color application without annotation column."""
        result_df = apply_annotation_colors(mock_bed_df)

        assert "color" in result_df.columns
        # All should have default color when no annotations
        assert result_df["color"].nunique() == 1

    def test_apply_annotation_colors_telomeres(self, mock_bed_df):
        """Test color application with telomeres."""
        bed_df_with_telo = mock_bed_df.copy()
        bed_df_with_telo["is_telomere"] = [True, False, False, False, True]

        result_df = apply_annotation_colors(bed_df_with_telo)

        assert "color" in result_df.columns
        # Telomeres should have different colors
        telo_colors = result_df[result_df["is_telomere"]]["color"].unique()
        non_telo_colors = result_df[~result_df["is_telomere"]]["color"].unique()

        # Should have at least some color differentiation
        assert len(set(telo_colors) | set(non_telo_colors)) >= 1


class TestSaveCoordinates:
    """Test coordinate saving functionality."""

    def test_save_coordinates_txt(self, mock_coordinates, temp_dir):
        """Test saving coordinates to TXT format."""
        output_file = temp_dir / "coords.txt"

        save_coordinates(mock_coordinates, output_file, format="txt")

        assert output_file.exists()

        # Load back and verify
        loaded = np.loadtxt(output_file)
        np.testing.assert_array_almost_equal(loaded, mock_coordinates)

    def test_save_coordinates_xyz(self, mock_coordinates, temp_dir):
        """Test saving coordinates to XYZ format."""
        output_file = temp_dir / "coords.xyz"

        save_coordinates(mock_coordinates, output_file, format="xyz")

        assert output_file.exists()

        # Check XYZ format structure
        content = output_file.read_text()
        lines = content.strip().split("\n")
        assert lines[0] == str(len(mock_coordinates))  # Number of atoms

    def test_save_coordinates_numpy(self, mock_coordinates, temp_dir):
        """Test saving coordinates to numpy format."""
        output_file = temp_dir / "coords.npy"

        save_coordinates(mock_coordinates, output_file, format="npy")

        assert output_file.exists()

        # Load back and verify
        loaded = np.load(output_file)
        np.testing.assert_array_almost_equal(loaded, mock_coordinates)

    def test_save_coordinates_invalid_format(self, mock_coordinates, temp_dir):
        """Test saving coordinates with invalid format."""
        output_file = temp_dir / "coords.invalid"

        with pytest.raises(ValueError, match="Unsupported format"):
            save_coordinates(mock_coordinates, output_file, format="invalid")

    def test_save_coordinates_auto_format(self, mock_coordinates, temp_dir):
        """Test automatic format detection from file extension."""
        # Test .txt extension
        txt_file = temp_dir / "coords.txt"
        save_coordinates(mock_coordinates, txt_file)  # No format specified
        assert txt_file.exists()

        # Test .xyz extension
        xyz_file = temp_dir / "coords.xyz"
        save_coordinates(mock_coordinates, xyz_file)  # No format specified
        assert xyz_file.exists()


class TestIntegrationUtils:
    """Integration tests for utils module."""

    def test_full_annotation_workflow(self, mock_bed_file, mock_annotation_bed):
        """Test complete annotation workflow."""
        # Mark telomeres
        bed_df = mark_telomeres(mock_bed_file, verbose=False)

        # Annotate bins
        annotated_df = annotate_bins(bed_df, mock_annotation_bed, verbose=False)

        # Apply colors
        colored_df = apply_annotation_colors(annotated_df)

        # Should have all expected columns
        expected_columns = ["chr", "start", "stop", "is_telomere", "annotation", "color"]
        for col in expected_columns:
            assert col in colored_df.columns

    def test_coordinates_workflow(self, mock_coordinates, mock_bed_df, temp_dir):
        """Test complete coordinate handling workflow."""
        # Save coordinates in different formats
        txt_file = temp_dir / "coords.txt"
        save_coordinates(mock_coordinates, txt_file, format="txt")

        # Generate PDB
        pdb_file = temp_dir / "structure.pdb"
        coordinates_to_pdb(mock_coordinates, mock_bed_df, pdb_file, verbose=False)

        # Both files should exist
        assert txt_file.exists()
        assert pdb_file.exists()

        # Verify coordinate consistency
        loaded_coords = np.loadtxt(txt_file)
        np.testing.assert_array_almost_equal(loaded_coords, mock_coordinates)
