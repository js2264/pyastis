from pathlib import Path
from click.testing import CliRunner
from pyastis.cli import cli


def test_parse_cool(toy_data_dir):
    coolf = Path.joinpath(toy_data_dir, "7E45DD.cool")
    runner = CliRunner()
    result = runner.invoke(cli, ["parse", str(coolf)])
    assert result.exit_code == 0


def test_parse_mcool(toy_data_dir):
    mcoolf = Path.joinpath(toy_data_dir, "7E45DD.mcool")
    runner = CliRunner()
    result = runner.invoke(cli, ["parse", str(mcoolf), "--resolution", "8000", "-o", "outtest"])
    assert result.exit_code == 0
    outf = Path("outtest.bins.bed")
    assert outf.exists()
    outf = Path("outtest.matrix.txt")
    assert outf.exists()
