"""Offline tests for `herring copynumber` (src/herring/copynumber.py) on simulated depth."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from herring.copynumber import CopyNumberError, Params, run_bioproject

ACC = "GCF_TEST.1"
P = Params(min_chrom_len=100_000, min_bin_windows=20)
CHROMS = {"chr1": 300_000, "chr2": 300_000, "chrUn": 4_500}
DUP = ("chr1", 100_000, 120_000)                 # copy number 3 in sample S2
BUSCO = [("chr2", s, s + 3000, f"b{i}") for i, s in enumerate(range(50_000, 250_000, 10_000))]
GENES = [("chr1", 105_000, 112_000, "g_dup"), ("chr2", 270_000, 275_500, "g_two")]


def _write_gz(path: Path, lines: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write("".join(line + "\n" for line in lines))


def _windows():
    rng = np.random.default_rng(1)
    rows = []
    for c, n in CHROMS.items():
        for s in range(0, n, 1000):
            e = min(s + 1000, n)
            mp = 0.2 if c == "chr2" and s < 20_000 else 1.0
            rows.append((c, s, e, float(rng.uniform(0.35, 0.55)), 0.0, mp))
    return rows


def _cn(sample, c, s):
    return 3 if sample == "S2" and c == DUP[0] and DUP[1] <= s < DUP[2] else 2


def _depth(gc, cn, rng):
    return 15 * cn * (1 + 3 * (gc - 0.45)) + rng.normal(0, 0.5)   # strong GC bias


@pytest.fixture
def setup(tmp_path):
    ref = tmp_path / "ref"
    win = _windows()
    _write_gz(ref / "windows" / "windows_1000.tsv.gz",
              ["chrom\tstart\tend\tgc\tn_frac\tmappability"] + [f"{c}\t{s}\t{e}\t{g:.3f}\t{n}\t{m}" for c, s, e, g, n, m in win])
    (ref / "chrom.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in CHROMS.items()))
    (ref / "masks").mkdir()
    (ref / "masks" / "busco_single_copy.bed").write_text("".join(f"{c}\t{s}\t{e}\t{n}\t.\t+\n" for c, s, e, n in BUSCO))
    results = tmp_path / "results"
    rng = np.random.default_rng(2)
    gc_of = {(c, s): g for c, s, e, g, n, m in win}
    for sample in ("S1", "S2"):
        d = results / "depth" / "PRJT" / sample
        for t in (0, 20):
            _write_gz(d / f"{sample}.{ACC}.w1000.q{t}.regions.bed.gz",
                      [f"{c}\t{s}\t{e}\t{_depth(g, _cn(sample, c, s), rng):.2f}" for c, s, e, g, n, m in win])
            _write_gz(d / f"{sample}.{ACC}.genes.q{t}.regions.bed.gz",
                      [f"{c}\t{s}\t{e}\t{gid}\t{_depth(gc_of[(c, s - s % 1000)], _cn(sample, c, s), rng):.2f}"
                       for c, s, e, gid in GENES])
    return results, ref


def _cn_track(path):
    with gzip.open(path, "rt") as fh:
        next(fh)
        return [(f[0], int(f[1]), float(f[3]) if f[3] != "NA" else None, f[4] == "1")
                for f in (line.split() for line in fh)]


def test_copy_number_recovers_dup_and_baseline(setup):
    results, ref = setup
    res = run_bioproject(results, "PRJT", ACC, ref, p=P, log=lambda m: None)
    assert res["done"] == ["S1", "S2"]
    out = results / "copynumber" / "PRJT"
    qc = json.loads((out / "S2" / f"S2.{ACC}.cn_qc.json").read_text())["tiers"]["q20"]
    assert qc["busco_genes"] == len(BUSCO)
    assert abs(qc["genome_median_cn"] - 2) < 0.05
    assert qc["busco_frac_cn_1.5_2.5"] == 1.0
    assert qc["windows_pass"] == 600 - 20          # chrUn and the low-mappability windows are masked
    assert qc["genome_cn_mad"] < 0.1                # GC bias removed

    track = _cn_track(out / "S2" / f"S2.{ACC}.w1000.q20.cn.bed.gz")
    dup = [cn for c, s, cn, ok in track if c == "chr1" and DUP[1] <= s < DUP[2]]
    assert abs(np.median(dup) - 3) < 0.1
    assert all(not ok for c, s, cn, ok in track if c == "chrUn")
    assert [ok for c, s, cn, ok in track if c == "chr2"][:21] == [False] * 20 + [True]

    with gzip.open(out / f"PRJT.{ACC}.genes.q0.cn.tsv.gz", "rt") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    assert rows[0] == ["gene_id", "S1", "S2"]
    by_gene = {r[0]: [float(x) for x in r[1:]] for r in rows[1:]}
    assert abs(by_gene["g_dup"][0] - 2) < 0.2 and abs(by_gene["g_dup"][1] - 3) < 0.2
    assert abs(by_gene["g_two"][1] - 2) < 0.2
    assert (out / f"PRJT.{ACC}.cn_qc.tsv").read_text().count("\n") == 1 + 2 * 2

    # A re-run skips finished samples but still writes the cohort files.
    again = run_bioproject(results, "PRJT", ACC, ref, p=P, log=lambda m: None)
    assert again["done"] == [] and again["skipped"] == ["S1", "S2"]


def test_depth_must_match_reference_windows(setup):
    results, ref = setup
    bad = results / "depth" / "PRJT" / "S1" / f"S1.{ACC}.w1000.q0.regions.bed.gz"
    with gzip.open(bad, "rt") as fh:
        lines = fh.read().splitlines()
    _write_gz(bad, lines[:-1])
    with pytest.raises(CopyNumberError, match="rows, the reference has"):
        run_bioproject(results, "PRJT", ACC, ref, samples=["S1"], p=P, log=lambda m: None)
    with pytest.raises(CopyNumberError, match="no GCF_TEST.1 depth for: S9"):
        run_bioproject(results, "PRJT", ACC, ref, samples=["S9"], p=P, log=lambda m: None)
