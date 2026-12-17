"""The report of a run (CONVENTIONS.md § 12): written by the pipeline at its end,
and by `pyastis report` from what a run left."""

import numpy as np
import pandas as pd
import pytest
import yaml

from pyastis import __version__, report
from pyastis._report import read_txt, report_files
from pyastis.cli import cli


@pytest.fixture(scope="module")
def run(tmp_path_factory, toy_data_dir_module):
    """A pipeline run on chromosome I of the test data: Poisson, its centromere
    annotated, a tenth of the bins filtered, the intermediate files kept."""
    from click.testing import CliRunner

    outdir = tmp_path_factory.mktemp("run")
    result = CliRunner().invoke(
        cli,
        [
            "pipeline",
            str(toy_data_dir_module / "7E45DD.cool"),
            str(outdir / "S1"),
            "-R",
            "chrI:0-230000",
            "--method",
            "poisson",
            "--seed",
            "42",
            "-p",
            "0.1",
            "-k",
            "--annotations",
            str(toy_data_dir_module / "S288c_centromeres.bed"),
            "-q",
        ],
    )
    assert result.exit_code == 0, result.output
    return outdir


@pytest.fixture(scope="module")
def toy_data_dir_module():
    from pathlib import Path

    return Path(__file__).resolve().parent.parent / "data"


class TestPipelineReport:
    def test_its_files(self, run):
        for name in report_files("S1"):
            assert (run / name).is_file(), name

    def test_report_txt_reads_back(self, run):
        sections, tables = read_txt(run / "S1.report.txt")
        assert list(sections) == ["report", "run", "commands", "contact_map", "mds", "refined"]
        assert sections["report"]["format_version"] == str(report.FORMAT_VERSION)
        assert sections["report"]["sample"] == "S1"
        assert sections["report"]["pyastis_version"] == __version__
        assert sections["report"]["log"].startswith("S1.pyastis_")
        assert sections["run"]["method"] == "poisson"
        assert sections["run"]["model"] == "poisson"
        assert sections["run"]["region"] == "chrI:0-230000"
        assert sections["run"]["percentage_to_filter"] == "0.1"
        assert sections["commands"]["pipeline"].startswith("pyastis pipeline ")

        contact_map = sections["contact_map"]
        assert contact_map["bins"] == "29"
        assert contact_map["chromosomes"] == "1"
        assert int(contact_map["contacts"]) > 0
        filtered = int(contact_map["filtered_bins"])
        assert filtered > 0
        assert float(contact_map["filtered_pct"]) == pytest.approx(100 * filtered / 29, abs=0.01)

        refined = sections["refined"]
        assert refined["method"] == "poisson"
        assert int(refined["beads"]) == 29 - filtered
        assert int(refined["beads_without_coordinates"]) == filtered
        assert refined["telomeres"] in ("0", "1", "2")
        assert refined["annotated_beads"] == "1"
        assert float(refined["radius_of_gyration"]) > 0
        assert float(refined["bead_distance_mean"]) > 0

        chromosomes = tables["chromosomes"]
        assert list(chromosomes.columns) == [
            "chromosome",
            "chain",
            "bins",
            "mds_beads",
            "mds_radius_of_gyration",
            "refined_beads",
            "refined_radius_of_gyration",
        ]
        assert chromosomes.iloc[0][["chromosome", "chain", "bins"]].tolist() == ["chrI", "A", "29"]

    def test_the_contacts_are_the_logs(self, run):
        sections, _ = read_txt(run / "S1.report.txt")
        log = (run / sections["report"]["log"]).read_text(encoding="utf-8")
        assert f"Contact map: 29 bins, {sections['contact_map']['contacts']} contacts" in log

    def test_multiqc_row(self, run):
        content = yaml.safe_load((run / "S1.report_mqc.yaml").read_text(encoding="utf-8"))
        assert content["id"] == "pyastis"
        assert content["plot_type"] == "generalstats"
        assert [next(iter(column)) for column in content["pconfig"]] == [key for key, _, _ in report.MQC_COLUMNS]
        row = content["data"]["S1"]
        assert row["bins"] == 29
        assert row["model"] == "poisson"
        assert set(row) == {"bins", "contacts", "filtered_pct", "chromosomes", "model"}

    def test_page(self, run):
        page = (run / "S1.report.html").read_text(encoding="utf-8")
        for place in ("plot-refined", "plot-mds", "plot-chromosomes", "table-chromosomes"):
            assert f'id="{place}"' in page
        assert 'href="S1.poisson.pdb"' in page
        assert 'href="S1.report.txt"' in page


class TestReportCommand:
    def test_refuses_an_earlier_report_without_force(self, cli_runner, run):
        before = (run / "S1.report.txt").read_text(encoding="utf-8")
        result = cli_runner.invoke(cli, ["report", str(run / "S1")])
        assert result.exit_code == 1
        assert "--force replaces it" in result.output
        assert (run / "S1.report.txt").read_text(encoding="utf-8") == before

    def test_rewrites_the_pipelines_report(self, cli_runner, run):
        before, _ = read_txt(run / "S1.report.txt")
        result = cli_runner.invoke(cli, ["report", str(run / "S1"), "--force"])
        assert result.exit_code == 0, result.output
        after, _ = read_txt(run / "S1.report.txt")
        for name in ("run", "commands", "contact_map", "mds", "refined"):
            assert after[name] == before[name], name

    def test_a_run_without_log(self, cli_runner, tmp_path, mock_bed_file, mock_coordinates):
        """Two chromosomes, written by convert: no log, no refined structure."""
        coordinates = tmp_path / "two.txt"
        np.savetxt(coordinates, mock_coordinates)
        result = cli_runner.invoke(cli, ["convert", str(coordinates), str(mock_bed_file), str(tmp_path / "two.mds"), "-q"])
        assert result.exit_code == 0, result.output
        result = cli_runner.invoke(cli, ["report", str(tmp_path / "two")])
        assert result.exit_code == 0, result.output
        sections, tables = read_txt(tmp_path / "two.report.txt")
        assert "refined" not in sections and "commands" not in sections
        assert sections["report"]["log"] is None
        assert sections["run"]["model"] == "mds"
        assert sections["run"]["input"] is None
        assert sections["contact_map"]["bins"] == "5"
        assert sections["contact_map"]["chromosomes"] == "2"
        assert sections["contact_map"]["contacts"] is None
        assert tables["chromosomes"]["chromosome"].tolist() == ["chr1", "chr2"]
        assert tables["chromosomes"]["bins"].tolist() == ["3", "2"]

    def test_no_structure(self, cli_runner, tmp_path):
        result = cli_runner.invoke(cli, ["report", str(tmp_path / "nothing")])
        assert result.exit_code == 1
        assert "No structure of the run" in result.output


class TestReadingWhatRunsLeave:
    def test_a_pdb_file_without_chain_remarks(self, tmp_path):
        """A PDB file written before REMARK 4: chains stand for chromosomes."""
        path = tmp_path / "old.mds.pdb"
        path.write_text(
            "REMARK   1 Generated by pyastis\n"
            "ATOM      1  CA  TEL A   1       0.000   0.000   0.000  1.00 20.00           C\n"
            "ATOM      2  CA  CE A   2       1.000   0.000   0.000  1.00 20.00           C\n"
            "ATOM      3  CA  TEL A   4      -1.500 -20.250 100.125  1.00 20.00           C\n"
            "END\n",
            encoding="utf-8",
        )
        structure = report.read_pdb(path)
        assert structure.chains == {}
        assert structure.chromosome("A") == "A"
        assert structure.beads["residue"].tolist() == [1, 2, 4]
        assert structure.beads["name"].tolist() == ["TEL", "CE", "TEL"]
        assert structure.beads.iloc[2][["x", "y", "z"]].tolist() == [-1.5, -20.25, 100.125]
        section = report.structure_section(structure, bins=None)
        assert section["beads_without_coordinates"] is None
        assert section["annotated_beads"] == 1
        # Bins 2 and 4 are not neighbours: one spacing only, between 1 and 2.
        assert section["bead_distance_mean"] == 1.0

    def test_the_latest_log(self, tmp_path):
        for stamp in ("20260101000000", "20261231235959"):
            (tmp_path / f"S1.pyastis_{stamp}.log").write_text("---\n", encoding="utf-8")
        (tmp_path / "S10.pyastis_20270101000000.log").write_text("---\n", encoding="utf-8")
        assert report.find_log(tmp_path / "S1").name == "S1.pyastis_20261231235959.log"
        assert report.find_log(tmp_path / "S2") is None

    def test_header_values(self):
        assert report._value("None") is None
        assert report._value("True") is True
        assert report._value("16000") == 16000
        assert report._value("-3.0") == -3.0
        assert report._value("chrI:0-1000") == "chrI:0-1000"

    def test_chromosome_figure(self):
        table = pd.DataFrame({"chromosome": ["chrI"], "mds_radius_of_gyration": [0.2]})
        figure = report.chromosome_figure(table, ["mds"])
        assert figure["data"][0]["y"] == [0.2]
