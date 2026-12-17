from pathlib import Path

from pyastis.cli import cli


class TestParseCLI:
    """Test the parse CLI command."""

    def test_parse_cool(self, toy_data_dir, cli_runner, temp_dir):
        """Test parsing a .cool file."""
        coolf = Path.joinpath(toy_data_dir, "7E45DD.cool")
        # Its outputs go in the working directory: a temporary one.
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["parse", str(coolf)])
            assert result.exit_code == 0

    def test_parse_mcool(self, toy_data_dir, cli_runner, temp_dir):
        """Test parsing a .mcool file with specific resolution."""
        mcoolf = Path.joinpath(toy_data_dir, "7E45DD.mcool")

        # Use temp directory for output
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["parse", str(mcoolf), "--resolution", "8000", "-o", "outtest"])
            assert result.exit_code == 0

            # Check output files exist
            outf = Path("outtest.bins.bed")
            assert outf.exists()
            outf = Path("outtest.matrix.txt")
            assert outf.exists()

    def test_parse_nonexistent_file(self, cli_runner, temp_dir):
        """Test parsing nonexistent file."""
        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["parse", "nonexistent.cool"])
            assert result.exit_code != 0

    def test_parse_help(self, cli_runner):
        """Test parse command help."""
        result = cli_runner.invoke(cli, ["parse", "--help"])
        assert result.exit_code == 0
        assert "Parse" in result.output or "cool" in result.output.lower()

    def test_parse_custom_output_prefix(self, toy_data_dir, cli_runner, temp_dir):
        """Test parse with custom output prefix."""
        coolf = Path.joinpath(toy_data_dir, "7E45DD.cool")

        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["parse", str(coolf), "-o", "custom_prefix"])
            assert result.exit_code == 0

    def test_parse_with_region(self, toy_data_dir, cli_runner, temp_dir):
        """Test parse with specific genomic region."""
        mcoolf = Path.joinpath(toy_data_dir, "7E45DD.mcool")

        with cli_runner.isolated_filesystem(temp_dir=str(temp_dir)):
            result = cli_runner.invoke(cli, ["parse", str(mcoolf), "-R", "chrI:10000-50000", "--resolution", "8000"])
            assert result.exit_code == 0
