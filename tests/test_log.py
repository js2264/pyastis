"""Logging: every command logs to stderr, and only the pipeline writes a log file
(CONVENTIONS.md § 11)."""

import logging
import re
from pathlib import Path

import pytest

from pyastis import __version__
from pyastis import log as pyastis_log
from pyastis.cli import cli

#: A record of the log file: hicstuff's format.
RECORD = re.compile(r"^\d{4}-\d{2}-\d{2},\d{2}:\d{2}:\d{2} :: (DEBUG|INFO|WARNING|ERROR|CRITICAL) :: ")


def run_pipeline(cli_runner, cool, prefix, *options):
    """Run the pipeline on chromosome I of the test data, in-process."""
    return cli_runner.invoke(cli, ["pipeline", str(cool), str(prefix), "-R", "chrI:0-230000", "--seed", "42", *options])


def log_files(directory):
    return sorted(Path(directory).glob("*.log"))


class TestPipelineLog:
    """The log file of a pipeline run."""

    def test_name_header_records_and_end(self, cli_runner, toy_cool_file, tmp_path):
        result = run_pipeline(cli_runner, toy_cool_file, tmp_path / "S1", "--method", "poisson")
        assert result.exit_code == 0, result.output
        (path,) = log_files(tmp_path)
        assert re.fullmatch(r"S1\.pyastis_\d{14}\.log", path.name)

        lines = path.read_text(encoding="utf-8").splitlines()
        end = lines.index("---")
        header = lines[:end]
        assert header[0] == f"## pyastis: v{__version__} log file"
        assert re.fullmatch(r"## date: \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}", header[1])
        assert header[2].startswith("## cmd: pyastis pipeline ")
        assert "--method poisson" in header[2]
        assert f"## cool_file: {toy_cool_file}" in header
        assert "## method: poisson" in header
        assert "## percentage-to-filter: 0.02" in header

        records = lines[end + 1 :]
        assert records and all(RECORD.match(line) for line in records)
        assert any("Contact map: 29 bins, " in line for line in records)
        assert any("Filtered out: 0 of 29 bins" in line for line in records)
        assert not any(" :: DEBUG :: " in line for line in records)
        assert re.search(r"Structures and report written after \d+h \d+m \d+s: .*S1\.poisson\.pdb", records[-1])

    def test_verbose_adds_debug_to_the_file(self, cli_runner, toy_cool_file, tmp_path):
        result = run_pipeline(cli_runner, toy_cool_file, tmp_path / "S1", "--mds-only", "-v")
        assert result.exit_code == 0, result.output
        (path,) = log_files(tmp_path)
        assert " :: DEBUG :: " in path.read_text(encoding="utf-8")
        assert "DEBUG :: " in result.output

    def test_quiet_never_limits_the_file(self, cli_runner, toy_cool_file, tmp_path):
        result = run_pipeline(cli_runner, toy_cool_file, tmp_path / "S1", "--mds-only", "-q")
        assert result.exit_code == 0, result.output
        assert "INFO :: " not in result.output
        (path,) = log_files(tmp_path)
        assert " :: INFO :: Contact map: " in path.read_text(encoding="utf-8")

    def test_a_failed_run_logs_why(self, cli_runner, toy_cool_file, tmp_path):
        result = cli_runner.invoke(cli, ["pipeline", str(toy_cool_file), str(tmp_path / "S1"), "-R", "chrI"])
        assert result.exit_code != 0
        (path,) = log_files(tmp_path)
        text = path.read_text(encoding="utf-8")
        assert " :: ERROR :: Error parsing region 'chrI'" in text
        assert " :: ERROR :: The run stopped" in text
        # The file is closed: the next command logs nothing more in it.
        cli_runner.invoke(cli, ["parse", str(toy_cool_file), "-o", str(tmp_path / "other"), "-R", "chrI:0-50000"])
        assert path.read_text(encoding="utf-8") == text


class TestSingleCommands:
    """A single command writes no log file, and logs to stderr."""

    def test_parse_model_convert_write_none(self, cli_runner, toy_cool_file, tmp_path):
        prefix = tmp_path / "out"
        result = cli_runner.invoke(cli, ["parse", str(toy_cool_file), "-o", str(prefix), "-R", "chrI:0-230000"])
        assert result.exit_code == 0, result.output
        assert "INFO :: Writing bins to " in result.output
        matrix, bins = f"{prefix}.matrix.txt", f"{prefix}.bins.bed"
        result = cli_runner.invoke(cli, ["model", matrix, bins, str(prefix), "--mds-only", "-q"])
        assert result.exit_code == 0, result.output
        assert "INFO :: " not in result.output
        result = cli_runner.invoke(cli, ["convert", f"{prefix}.mds.txt", bins, f"{prefix}.mds", "-v"])
        assert result.exit_code == 0, result.output
        assert "DEBUG :: " in result.output
        assert log_files(tmp_path) == []


class TestHelpers:
    def test_duration(self):
        assert pyastis_log.duration(1051) == "0h 17m 31s"
        assert pyastis_log.duration(0.4) == "0h 0m 0s"

    def test_log_file_name(self):
        path = pyastis_log.log_file_name("results/S1")
        assert path.parent == Path("results")
        assert re.fullmatch(r"S1\.pyastis_\d{14}\.log", path.name)

    @pytest.mark.parametrize(
        ("verbose", "quiet", "level"),
        [(False, False, "INFO"), (True, False, "DEBUG"), (False, True, "WARNING"), (True, True, "WARNING")],
    )
    def test_configure_replaces_its_handler(self, verbose, quiet, level):
        pyastis_log.configure()
        pyastis_log.configure(verbose=verbose, quiet=quiet)
        handlers = [handler for handler in pyastis_log.logger.handlers if isinstance(handler, pyastis_log._Stderr)]
        assert len(handlers) == 1
        assert logging.getLevelName(handlers[0].level) == level
