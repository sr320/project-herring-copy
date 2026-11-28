"""Offline tests for `herring samplesheet` (src/herring/samplesheet.py)."""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from herring import samplesheet
from herring.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    (r / "data").mkdir(parents=True)
    shutil.copy(REPO_ROOT / "data" / "data_host.yaml", r / "data")
    (r / "data" / "mirror_projects.yaml").write_text(
        "library_strategies: [WGS]\nplatforms: [ILLUMINA]\nlibrary_sources: [GENOMIC]\ntaxids: [7950]\n"
        "projects:\n  - accession: PRJT\n    note: t\nexclude_runs:\n  SRR9: bad\n")
    return r


def _run(run, sample, alias, files, strategy="WGS", reads="100"):
    paired = len(files) == 2
    return {"run_accession": run, "sample_accession": sample, "sample_alias": alias,
            "library_strategy": strategy, "library_layout": "PAIRED" if paired else "SINGLE",
            "library_source": "GENOMIC", "instrument_platform": "ILLUMINA", "tax_id": "7950",
            "read_count": reads, "base_count": "1",
            "fastq_ftp": ";".join(f"ftp.sra.ebi.ac.uk/vol1/{f}" for f in files),
            "fastq_md5": ";".join(f"ena-{f}" for f in files),
            "fastq_bytes": ";".join("10" for _ in files)}


REPORT = [
    _run("SRR1", "SAMN1", "fish 1", ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz"]),
    _run("SRR2", "SAMN1", "fish 1", ["SRR2_1.fastq.gz", "SRR2_2.fastq.gz"]),     # second run, same fish
    _run("SRR3", "SAMN3", "", ["SRR3.fastq.gz"]),                                # single-end, no alias
    _run("SRR4", "SAMN4", "dup", ["SRR4_1.fastq.gz", "SRR4_2.fastq.gz"]),
    _run("SRR5", "SAMN5", "dup", ["SRR5_1.fastq.gz", "SRR5_2.fastq.gz"]),        # alias clash
    _run("SRR6", "SAMN6", "x", ["SRR6_1.fastq.gz", "SRR6_2.fastq.gz"], strategy="RNA-Seq"),
    _run("SRR9", "SAMN9", "x", ["SRR9_1.fastq.gz", "SRR9_2.fastq.gz"]),          # excluded
]


def _ledger(files, stale=()):
    return {f: {"run_accession": f.split("_")[0].split(".")[0], "file": f, "md5": f"gannet-{f}",
                "ena_md5": "old" if f in stale else f"ena-{f}"} for f in files}


ALL = ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz", "SRR2_1.fastq.gz", "SRR2_2.fastq.gz", "SRR3.fastq.gz",
       "SRR4_1.fastq.gz", "SRR4_2.fastq.gz", "SRR5_1.fastq.gz"]   # SRR5 half mirrored


def test_rows_group_runs_into_samples(repo):
    rows, notes = samplesheet.build(repo, "PRJT", _ledger(ALL), fetch_runs=lambda a: REPORT)
    got = [(r["sample_id"], r["run_accession"], r["layout"]) for r in rows]
    assert got == [("SAMN3", "SRR3", "SINGLE"), ("SAMN4", "SRR4", "PAIRED"),
                   ("fish_1", "SRR1", "PAIRED"), ("fish_1", "SRR2", "PAIRED")]
    srr1 = rows[2]
    assert srr1["md5_1"] == "gannet-SRR1_1.fastq.gz" and srr1["fastq_2"] == "SRR1_2.fastq.gz"
    assert rows[0]["fastq_2"] == "" and rows[0]["md5_2"] == ""
    assert any("not (fully) on gannet" in n and "SRR5" in n for n in notes)
    assert any("excluded" in n for n in notes)


def test_stale_ledger_rows_and_filters(repo):
    rows, notes = samplesheet.build(repo, "PRJT", _ledger(ALL, stale={"SRR4_2.fastq.gz"}),
                                    runs=["SRR4", "SRR1"], fetch_runs=lambda a: REPORT)
    assert [r["run_accession"] for r in rows] == ["SRR1"]
    rows, _ = samplesheet.build(repo, "PRJT", _ledger(ALL), limit=1, fetch_runs=lambda a: REPORT)
    assert {r["sample_id"] for r in rows} == {"SAMN3"}


def test_cli_writes_sheet(repo, tmp_path, monkeypatch):
    monkeypatch.setenv("HERRING_REPO", str(repo))
    monkeypatch.setattr("herring.samplesheet.fetch_run_report", lambda a: REPORT)
    ledger = tmp_path / "mirror_manifest.tsv"
    rows = _ledger(ALL).values()
    with ledger.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["run_accession", "file", "md5", "ena_md5"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    out = tmp_path / "sheet.tsv"
    res = CliRunner().invoke(main, ["samplesheet", "--accession", "PRJT", "--ledger", str(ledger), "--out", str(out)])
    assert res.exit_code == 0, res.output
    sheet = list(csv.DictReader(out.open(), delimiter="\t"))
    assert list(sheet[0]) == samplesheet.COLUMNS and len(sheet) == 4
