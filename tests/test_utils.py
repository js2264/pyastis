import numpy as np
import pandas as pd
import pytest
from pathlib import Path
from unittest.mock import patch, MagicMock

from pyastis.utils import mark_telomeres, annotate_bins, coordinates_to_pdb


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
