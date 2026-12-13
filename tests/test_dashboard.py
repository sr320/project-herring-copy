"""Offline tests for `herring build-dashboard` (src/herring/dashboard.py)."""
from __future__ import annotations

import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pytest
from click.testing import CliRunner

from herring.cli import main
from herring.dashboard import build, mirror_summary, sampling_through_time

REPO_ROOT = Path(__file__).resolve().parents[1]
HEADER = ["run_accession", "study_accession", "scientific_name", "library_strategy", "library_source",
          "library_layout", "instrument_platform", "base_count", "country", "collection_date", "study_title"]


def _inv(path: Path, rows: list[list[str]]) -> None:
    path.write_text("\t".join(HEADER) + "\n" + "".join("\t".join(r) + "\n" for r in rows))


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    (r / "data").mkdir(parents=True)
    (r / "metadata").mkdir()
    shutil.copy(REPO_ROOT / "data" / "data_host.yaml", r / "data")
    shutil.copy(REPO_ROOT / "data" / "phases.yaml", r / "data")
    (r / "data" / "findings.yaml").write_text(
        "findings:\n"
        "  - {title: Old, text: a, phase: '1', date: 2026-11-01, source: docs/validation.md}\n"
        "  - {title: New, text: b, phase: '2', date: 2026-12-01, source: 'https://example.org/x'}\n"
        "  - {title: Bare, text: c, phase: '2', date: 2026-11-15}\n")
    (r / "data" / "mirror_projects.yaml").write_text(
        "library_strategies: [WGS]\nplatforms: [ILLUMINA]\nlibrary_sources: [GENOMIC]\ntaxids: [7950, 30724]\n"
        "projects:\n  - accession: PRJA\n    note: a\n  - accession: PRJB\n    note: b\n")
    wgs = ["WGS", "GENOMIC", "PAIRED", "ILLUMINA"]
    # An older inventory that must be ignored in favour of the newer one.
    _inv(r / "metadata" / "ena-runs-clupea-harengus-2026-01-01.tsv",
         [["OLD1", "PRJA", "Clupea harengus", *wgs, "100", "Norway", "2001-01-01", "t"]])
    _inv(r / "metadata" / "ena-runs-clupea-harengus-2026-11-25.tsv", [
        ["R1", "PRJA", "Clupea harengus", *wgs, "1000000000", "Sweden: Baltic", "2010-05-01", "t"],
        ["R2", "PRJA", "Clupea harengus", *wgs, "1000000000", "Sweden", "2012", "t"],
        ["R3", "PRJA", "Clupea harengus", "RNA-Seq", "TRANSCRIPTOMIC", "PAIRED", "ILLUMINA", "5", "", "", "t"],
        ["R4", "PRJA", "Clupea harengus", "WGS", "GENOMIC", "SINGLE", "PACBIO_SMRT", "5", "", "", "t"],
        ["R5", "PRJA", "Clupea harengus", *wgs, "1", "", "1905", "t"],
        ["R6", "PRJX", "Clupea harengus", *wgs, "1", "", "2010", "t"],
    ])
    _inv(r / "metadata" / "ena-runs-clupea-pallasii-2026-11-25.tsv", [
        ["P1", "PRJB", "Clupea pallasii", *wgs, "2000000000", "USA: Alaska", "2010", "t"],
        ["P2", "PRJB", "Clupea pallasii", *wgs, "2000000000", "", "", "t"],
    ])
    return r


def _files(acc, runs):
    return [{"run_accession": run, "file": f"{run}_{m}.fastq.gz", "md5": f"md5-{run}-{m}", "bytes": "1000000000"}
            for run in runs for m in (1, 2)]


def _row(run, m, md5, source="ncbi_sra", date="2026-11-25"):
    return {"run_accession": run, "file": f"{run}_{m}.fastq.gz", "md5": "local", "ena_md5": md5,
            "bytes": "1000000000", "source": source, "mirrored_on": date}


NOW = datetime(2026, 11, 25, tzinfo=timezone.utc)


def test_build_counts_only_in_scope_runs_from_newest_inventory(repo):
    data = build(repo, wanted={"PRJA": _files("PRJA", ["R1", "R2", "R5"]), "PRJB": _files("PRJB", ["P1", "P2"])},
                 ledgers={"PRJA": {}, "PRJB": {}}, repo_url="u", url_base="https://host/x", now=NOW)
    a, b = data["projects"]
    assert a["runs"] == 3 and a["species"] == {"Atlantic": 3}
    assert a["countries"] == ["Sweden"] and a["years"] == [1905, 2012]
    assert b["undated"] == 1 and b["countries"] == ["USA"]
    assert data["totals"]["runs_by_species"] == {"Atlantic": 3, "Pacific": 2}
    assert data["totals"]["gb_planned"] == 10.0 and data["totals"]["files_planned"] == 10
    assert data["ena_available"] and data["mirror_available"]
    assert a["mirror_url"] == "https://host/x/raw/PRJA/"
    assert [p["id"] for p in data["phases"]][:2] == ["0", "0b"]
    f = data["findings"]
    assert [x["title"] for x in f] == ["New", "Bare", "Old"]
    assert f[0]["source"] == "https://example.org/x" and f[1]["source"] is None
    assert f[2]["source"].endswith("/blob/main/docs/validation.md") and f[2]["date"] == "2026-11-01"


def test_mirror_progress_and_state(repo):
    files = _files("PRJA", ["R1", "R2"])
    ledger = {r["file"]: r for r in [
        _row("R1", 1, "md5-R1-1"), _row("R1", 2, "md5-R1-2", source="fastq_ftp", date="2026-11-26"),
        _row("R2", 1, "stale-md5"),          # ENA changed it since: not counted
    ]}
    m = mirror_summary(files, ledger)
    assert m == {"files": 2, "gb": 2.0, "runs": 1, "from_ncbi": 1, "from_ena": 1, "last_mirrored": "2026-11-26"}
    data = build(repo, wanted={"PRJA": files, "PRJB": _files("PRJB", ["P1"])},
                 ledgers={"PRJA": ledger, "PRJB": {f["file"]: _row("P1", f["file"][-10], f["md5"]) for f in _files("PRJB", ["P1"])}},
                 repo_url="u", url_base=None, now=NOW)
    assert [p["state"] for p in data["projects"]] == ["mirroring", "complete"]
    assert data["totals"]["projects_complete"] == 1 and data["totals"]["mirrored_gb"] == 4.0


def test_unreadable_sources_are_flagged_not_guessed(repo):
    data = build(repo, wanted={"PRJA": None, "PRJB": None}, ledgers=None, repo_url="u", url_base=None, now=NOW)
    assert not data["ena_available"] and not data["mirror_available"]
    assert all(p["mirror"] is None and p["gb_planned"] is None for p in data["projects"])
    assert data["totals"]["planned_complete"] is False


def test_sampling_through_time_fills_years_and_sets_aside_early_dates(repo):
    from herring.dashboard import load_inventory
    from herring.mirror import load_mirror_config
    t = sampling_through_time(load_inventory(repo), load_mirror_config(repo))
    assert t["years"] == [2010, 2011, 2012]
    atl, pac = t["series"]
    assert atl["counts"] == [1, 0, 1] and atl["early"] == 1 and atl["undated"] == 0
    assert pac["counts"] == [1, 0, 0] and pac["undated"] == 1


def test_cli_offline(repo, tmp_path, monkeypatch):
    monkeypatch.setenv("HERRING_REPO", str(repo))
    out = tmp_path / "site" / "data.json"
    res = CliRunner().invoke(main, ["build-dashboard", "--no-ena", "--no-mirror", "--no-results", "--out", str(out)])
    assert res.exit_code == 0, res.output
    data = json.loads(out.read_text())
    assert data["totals"]["projects"] == 2 and not data["mirror_available"]


QC = ("sample\ttier\tmedian_depth_pass\tbusco_baseline_depth\tgenome_median_cn\tgenome_cn_mad\tbusco_genes\t"
      "busco_cn_mad\tbusco_frac_cn_1.5_2.5\twindows_pass\n"
      "S1\tq0\t30\t31\t1.9\t0.2\t1737\t0.13\t0.96\t430035\n"
      "S1\tq20\t29\t30\t1.92\t0.2\t1737\t0.13\t0.95\t430035\n"
      "S2\tq20\t2\t2.1\t1.95\t0.3\t1737\t0.2\t0.70\t430035\n")


def _index(*names):
    return "<a href=\"?C=N;O=D\">Name</a><a href=\"/v1_web/\">Parent</a>" + "".join(f'<a href="{n}">{n}</a>' for n in names)


def test_read_results_counts_aligned_and_parses_qc():
    import urllib.error

    from herring.dashboard import read_results
    base = "https://h/p"
    pages = {
        f"{base}/depth/PRJA/": _index("S1/", "S2/", "S3/"),
        f"{base}/copynumber/PRJA/": _index("S1/", "PRJA.GCF_040183275.1.cn_qc.tsv",
                                           "PRJA.GCF_040183275.1.genes.q20.cn.tsv.gz", "PRJA.GCA_056790095.1.cn_qc.tsv"),
        f"{base}/copynumber/PRJA/PRJA.GCF_040183275.1.cn_qc.tsv": QC,
        f"{base}/copynumber/PRJA/PRJA.GCA_056790095.1.cn_qc.tsv": QC,
    }

    def get(url):
        if url not in pages:
            raise urllib.error.HTTPError(url, 404, "nf", {}, None)
        return pages[url]

    res = read_results(base + "/", ["PRJA", "PRJB"], get)
    assert res["aligned"] == {"PRJA": 3, "PRJB": 0}
    gcf = next(c for c in res["cohorts"] if c["assembly_accession"] == "GCF_040183275.1")
    assert [s["sample"] for s in gcf["samples"]] == ["S1", "S2"]          # q20 tier only
    assert gcf["matrix_urls"] == {"q20": f"{base}/copynumber/PRJA/PRJA.GCF_040183275.1.genes.q20.cn.tsv.gz"}

    def down(url):
        raise urllib.error.URLError("unreachable")
    assert read_results(base, ["PRJA"], down) is None


def test_results_summary_in_build(repo):
    (repo / "data" / "reference").mkdir()
    shutil.copy(REPO_ROOT / "data" / "reference" / "genome_assemblies.yaml", repo / "data" / "reference")
    from herring.dashboard import cohort_qc
    results = {"aligned": {"PRJA": 3},
               "cohorts": [{"bioproject": "PRJA", "assembly_accession": a, "samples": cohort_qc(QC),
                            "qc_url": "q", "matrix_urls": {}} for a in ("GCA_056790095.1", "GCF_040183275.1")]}
    data = build(repo, wanted={"PRJA": None, "PRJB": None}, ledgers=None, repo_url="u", url_base=None,
                 results=results, now=NOW)
    r = data["results"]
    assert data["results_available"] and r["default_assembly"] == "Ch_v3.1"
    assert [c["assembly"] for c in r["cohorts"]] == ["Ch_v3.1", "Clupal_KotzSound"]   # default first
    c = r["cohorts"][0]
    assert c["n"] == 2 and c["aligned"] == 3 and c["species"] == "Atlantic"
    assert c["median_depth"] == 15.5 and c["min_busco_frac"] == 0.7
    assert r["with_copy_number"] == 2 and r["aligned"] == 3


def test_excluded_runs_are_counted_per_project(repo):
    cfg = repo / "data" / "mirror_projects.yaml"
    cfg.write_text(cfg.read_text() + 'exclude_runs:\n  R2: "broken at ENA and NCBI"\n  ZZ9: "not in scope"\n')
    data = build(repo, wanted={"PRJA": None, "PRJB": None}, ledgers=None, repo_url="u", url_base=None, now=NOW)
    assert [p["excluded_runs"] for p in data["projects"]] == [1, 0]
    assert data["totals"]["excluded_runs"] == 1


DEPTH_TIER = ("fish\tset\tdepth\ttier\tblock_kb\tblocks\ttruth_altered\tsensitivity\tsensitivity_gain\t"
              "sensitivity_loss\tfpr\tprecision\n"
              "F1\tPRJX\tfull\tq0\t1\t100\t10\t0.4\t0.2\t0.6\t0.1\t0.05\n"
              "F2\tPRJX\tfull\tq0\t1\t100\t20\t0.2\tNA\t0.4\t0.3\t0.03\n"
              "F1\tPRJX\tfull\tq20\t1\t100\t10\t0.9\t0.9\t0.9\t0.0\t0.9\n"
              "POOL2\tPRJX\tfull\tq0\t1\t100\t15\t1\t1\t1\t0\t1\n")
CALLS = ("set\tdepth\tcaller\tclass\tsize_bin\ttp_base\tfn\ttp_comp\tfp\tfish\trecall\tprecision\tf1\n"
         "PRJX\tfull\tmanta\tDEL\tall\t3\t1\t3\t1\t2\t0.75\t0.75\t0.75\n"
         "PRJX\tfull\tmanta\tDEL\t1-10kb\t1\t1\t1\t0\t2\t0.5\t1\t0.67\n"
         "PRJX\tfull\tmanta\tGAIN\tall\t0\t5\t0\t1\t2\t0\t0\tNA\n"
         "PRJX-ds2x\t2x\tdelly\tDEL\tall\t0\t4\t0\t0\t2\t0\tNA\tNA\n")


def test_validation_summary_means_fish_not_pool_at_mapq0():
    from herring.dashboard import validation_summary
    v = validation_summary(DEPTH_TIER, CALLS)
    (d,) = v["depth"]
    assert d["depth"] == "full" and d["block_kb"] == 1 and d["fish"] == 2 and d["truth_altered"] == 30
    assert d["sensitivity"] == pytest.approx(0.3) and d["sensitivity_gain"] == pytest.approx(0.2)
    assert d["fpr"] == pytest.approx(0.2)
    calls = {(c["caller"], c["depth"], c["size_bin"]): c for c in v["calls"]}
    assert set(calls) == {("manta", "full", "all"), ("manta", "full", "1-10kb"), ("delly", "2x", "all")}
    assert calls[("manta", "full", "all")]["truth_events"] == 4
    assert calls[("delly", "2x", "all")]["precision"] is None


def test_read_validation_from_gannet():
    import urllib.error

    from herring.dashboard import read_validation
    pages = {"https://h/p/validation/depth_tier.tsv": DEPTH_TIER, "https://h/p/validation/calls.tsv": CALLS}

    def get(url):
        if url not in pages:
            raise urllib.error.HTTPError(url, 404, "nf", {}, None)
        return pages[url]
    v = read_validation("https://h/p/", get)
    assert v["thresholds_url"] == "https://h/p/validation/thresholds.tsv" and len(v["depth"]) == 1
    assert read_validation("https://h/q", get) is None
