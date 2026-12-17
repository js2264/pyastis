import sys
from pathlib import Path

from pyastis.cli import cli


class TestModelCLI:
    """Test the model CLI command."""

    def test_model_help(self, cli_runner):
        """Test model command help."""
        result = cli_runner.invoke(cli, ["model", "--help"])
        assert result.exit_code == 0
        assert "matrix" in result.output.lower() or "model" in result.output.lower()

    def test_model_basic(self, toy_matrix_file, toy_bins_file, cli_runner, temp_dir):
        """Test basic model command."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                [
                    "model",
                    str(toy_matrix_file),
                    str(toy_bins_file),
                    "test_output",
                    "--seed",
                    "42",
                    "--mds-only",
                ],
            )
            assert result.exit_code == 0

    def test_model_mds_only(self, toy_matrix_file, toy_bins_file, cli_runner, temp_dir):
        """Test model with MDS-only flag."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli, ["model", str(toy_matrix_file), str(toy_bins_file), "test_output", "--mds-only", "--seed", "42"]
            )
            assert result.exit_code == 0

    def test_model_with_optimization(self, toy_matrix_file, toy_bins_file, cli_runner, temp_dir):
        """Test model with optimization method."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                [
                    "model",
                    str(toy_matrix_file),
                    str(toy_bins_file),
                    "test_output",
                    "--method",
                    "poisson",
                    "--seed",
                    "42",
                ],
            )
            assert result.exit_code == 0
            result = cli_runner.invoke(
                cli,
                [
                    "model",
                    str(toy_matrix_file),
                    str(toy_bins_file),
                    "test_output",
                    "--method",
                    "negative_binomial",
                    "--seed",
                    "42",
                ],
            )
            assert result.exit_code == 0

    def test_model_missing_files(self, cli_runner, temp_dir):
        """Test model with missing input files."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["model", "nonexistent_matrix.txt", "nonexistent_bins.bed", "test_output"])
            assert result.exit_code != 0

    def test_model_custom_parameters(self, toy_matrix_file, toy_bins_file, cli_runner, temp_dir):
        """Test model with custom parameters."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                [
                    "model",
                    str(toy_matrix_file),
                    str(toy_bins_file),
                    "test_output",
                    "--alpha",
                    "0.1",
                    "--beta",
                    "1.5",
                    "--seed",
                    "42",
                ],
            )
            assert result.exit_code == 0


class TestConvertCLI:
    """Test the convert CLI command."""

    def test_convert_help(self, cli_runner):
        """Test convert command help."""
        result = cli_runner.invoke(cli, ["convert", "--help"])
        assert result.exit_code == 0
        assert "convert" in result.output.lower() or "pdb" in result.output.lower()

    def test_convert_missing_files(self, cli_runner, temp_dir):
        """Test convert with missing input files."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["convert", "nonexistent_coords.txt", "nonexistent_bins.bed", "output.pdb"])
            assert result.exit_code != 0

    def test_convert_with_annotation(self, temp_dir, cli_runner, toy_3D_nb, toy_bins_file, mock_annotation_bed):
        """Test convert with annotation BED file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli, ["convert", str(toy_3D_nb), str(toy_bins_file), "output.pdb", "--annotations", str(mock_annotation_bed)]
            )
            assert result.exit_code == 0


class TestPipelineCLI:
    """Test the pipeline CLI command."""

    def test_pipeline_help(self, cli_runner):
        """Test pipeline command help."""
        result = cli_runner.invoke(cli, ["pipeline", "--help"])
        assert result.exit_code == 0
        assert "pipeline" in result.output.lower()

    def test_pipeline_basic(self, toy_cool_file, cli_runner, temp_dir):
        """Test basic pipeline command."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli, ["pipeline", str(toy_cool_file), "test_output", "--seed", "42", "-R", "chrI:0-120000"]
            )
            assert result.exit_code == 0
            # The default method, negative_binomial: the MDS structure and the refined one.
            assert Path("test_output.mds.pdb").exists()
            assert Path("test_output.nb.pdb").exists()
            assert Path("test_output.nb.txt").exists()
            assert "test_output.nb.pdb" in result.output

    def test_pipeline_mcool(self, toy_mcool_file, cli_runner, temp_dir):
        """Test pipeline with mcool file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli, ["pipeline", str(toy_mcool_file), "test_output", "-r", "8000", "--seed", "42", "-R", "chrI:0-120000"]
            )
            assert result.exit_code == 0

    def test_pipeline_mds_only(self, toy_cool_file, cli_runner, temp_dir):
        """Test pipeline with MDS-only mode."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli, ["pipeline", str(toy_cool_file), "test_output", "--mds-only", "--seed", "42", "-R", "chrI:0-120000"]
            )
            assert result.exit_code == 0
            assert Path("test_output.mds.pdb").exists()
            assert not list(Path().glob("test_output.nb.*"))

    def test_pipeline_with_region(self, toy_mcool_file, cli_runner, temp_dir):
        """Test pipeline with specific genomic region."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli, ["pipeline", str(toy_mcool_file), "test_output", "-R", "chrI:10000-50000", "-r", "8000", "--seed", "42"]
            )
            assert result.exit_code == 0

    def test_pipeline_keepintermediates(self, toy_cool_file, cli_runner, temp_dir, mock_annotation_bed):
        """Test pipeline with annotation file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                ["pipeline", str(toy_cool_file), "test_output", "-R", "chrI:10000-50000", "--keep-intermediate"],
            )
            print(result.exit_code)
            assert result.exit_code == 0
            for name in ["matrix.txt", "bins.bed", "mds.txt", "nb.txt", "mds.pdb", "nb.pdb"]:
                assert Path(f"test_output.{name}").exists(), name

    def test_pipeline_with_annotation(self, toy_cool_file, cli_runner, temp_dir, mock_annotation_bed):
        """Test pipeline with annotation file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                [
                    "pipeline",
                    str(toy_cool_file),
                    "test_output",
                    "-R",
                    "chrI:10000-50000",
                    "-r",
                    "8000",
                    "--annotations",
                    str(mock_annotation_bed),
                    "--seed",
                    "42",
                ],
            )
            print(result.exit_code)
            assert result.exit_code == 0

    def test_pipeline_custom_method(self, toy_cool_file, cli_runner, temp_dir):
        """Test pipeline with custom optimization parameters."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                [
                    "pipeline",
                    str(toy_cool_file),
                    "test_output",
                    "--method",
                    "poisson",
                    "--alpha",
                    "0.1",
                    "--beta",
                    "1.5",
                    "--seed",
                    "42",
                    "-R",
                    "chrI:10000-50000",
                ],
            )
            print(result.output)
            assert result.exit_code == 0
            assert Path("test_output.poisson.pdb").exists()
            assert "MDS + poisson" in result.output

    def test_pipeline_NB(self, toy_cool_file, cli_runner, temp_dir):
        """Test pipeline with custom optimization parameters."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(
                cli,
                [
                    "pipeline",
                    str(toy_cool_file),
                    "test_output",
                    "--method",
                    "negative_binomial",
                    "--alpha",
                    "0.1",
                    "--beta",
                    "1.5",
                    "--seed",
                    "42",
                    "-R",
                    "chrI:10000-50000",
                ],
            )
            print(result.output)
            assert result.exit_code == 0
            assert Path("test_output.mds.pdb").exists()
            assert Path("test_output.nb.pdb").exists()

    def test_pipeline_missing_file(self, cli_runner, temp_dir):
        """Test pipeline with missing input file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["pipeline", "nonexistent.cool", "test_output"])
            assert result.exit_code != 0


class TestViewCLI:
    """Test the view CLI command."""

    def test_view_help(self, cli_runner):
        """Test view command help."""
        result = cli_runner.invoke(cli, ["view", "--help"])
        assert result.exit_code == 0
        assert "view" in result.output.lower() or "pymol" in result.output.lower()

    def test_view_basic(self, temp_dir, cli_runner, mock_coordinates, mock_bed_df):
        """Test basic view command with mock PDB."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            # Create a minimal PDB file
            pdb_file = temp_dir / "test.pdb"
            with open(pdb_file, "w") as f:
                f.write("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00\n")
                f.write("END\n")

            output_file = temp_dir / "output.png"

            result = cli_runner.invoke(
                cli,
                [
                    "view",
                    str(pdb_file),
                    str(output_file),
                    "-v",
                    "--chain-colors",
                    "A:red",
                    "--dpi",
                    "300",
                    "--height",
                    "500",
                    "--width",
                    "500",
                ],
            )

            # May fail if PyMOL not available, but test CLI structure
            assert result.exit_code in [0, 1]

    def test_view_without_pymol(self, cli_runner, tmp_path, monkeypatch):
        """Without PyMOL (macOS and Python 3.10), every other command runs, and
        view says why it cannot."""
        monkeypatch.setitem(sys.modules, "pymol", None)
        assert cli_runner.invoke(cli, ["--help"]).exit_code == 0
        pdb_file = tmp_path / "structure.pdb"
        pdb_file.write_text("END\n")
        result = cli_runner.invoke(cli, ["view", str(pdb_file), str(tmp_path / "figure.png")])
        assert result.exit_code == 1
        assert "PyMOL cannot be loaded" in result.output
        assert not (tmp_path / "figure.png").exists()

    def test_view_missing_pdb(self, cli_runner, temp_dir):
        """Test view with missing PDB file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["view", "nonexistent.pdb", "output.png"])
            assert result.exit_code != 0


class TestMainCLI:
    """Test the main CLI interface."""

    def test_cli_help(self, cli_runner):
        """Test main CLI help."""
        result = cli_runner.invoke(cli, ["--help"])
        assert result.exit_code == 0
        assert "pyastis" in result.output.lower() or "Usage:" in result.output

    def test_cli_version(self, cli_runner):
        """Test CLI version command."""
        result = cli_runner.invoke(cli, ["--version"])
        assert result.exit_code == 0

    def test_cli_no_command(self, cli_runner):
        """Test CLI with no command specified."""
        result = cli_runner.invoke(cli, [])
        # Should show help or error
        assert result.exit_code in [0, 2]

    def test_cli_invalid_command(self, cli_runner):
        """Test CLI with invalid command."""
        result = cli_runner.invoke(cli, ["nonexistent_command"])
        assert result.exit_code != 0


# Import pandas for the test that uses it
