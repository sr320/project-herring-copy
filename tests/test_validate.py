import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from herring.validate import (
    ValidateError,
    ValidateParams,
    blocks,
    depth_label,
    run_validate,
    score_blocks,
)

ACC = "TEST"


def write_gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def test_depth_label():
    assert depth_label("PRJX", "PRJX") == "full"
    assert depth_label("PRJX-ds5x", "PRJX") == "5x"
    with pytest.raises(ValidateError):
        depth_label("PRJY", "PRJX")


def test_blocks_stay_in_chromosome_and_need_every_window_usable():
    chrom = ["a"] * 5 + ["b"] * 4
    usable = np.ones(9, dtype=bool)
    usable[1] = False
    idx = blocks(chrom, usable, 2)
    assert idx.tolist() == [[2, 3], [5, 6], [7, 8]]       # [0,1] has an unusable window; 4 is a remainder
    assert blocks(chrom, usable, 10).shape == (0, 10)


def test_score_blocks():
    truth = np.array([2, 2, 2, 2, 3, 3, 1, 1.0])
    est = np.array([2.1, 1.9, 2.6, 2.0, 2.9, 2.2, 1.1, 2.0])
    s = score_blocks(truth, est, 0.5)
    assert s["truth_altered"] == 4 and s["truth_cn2"] == 4
    assert s["sensitivity"] == pytest.approx(2 / 4)
    assert s["sensitivity_gain"] == pytest.approx(1 / 2)
    assert s["fpr"] == pytest.approx(1 / 4)
    assert s["precision"] == pytest.approx(2 / 3)
    assert score_blocks(np.array([]), np.array([]), 0.5) == {"blocks": 0}


def make_results(tmp: Path, n=40):
    """Two fish; truth 2 everywhere except a 10-window gain (cn 3) and a 10-window loss (cn 1)."""
    truth = np.full(n, 2.0)
    truth[10:20] = 3
    truth[25:35] = 1
    for fish, sample in (("F1", "S1"), ("F2", "S2")):
        rows = "".join(f"chr1\t{i * 1000}\t{i * 1000 + 1000}\t1\t1\t{int(truth[i])}\n" for i in range(n))
        write_gz(tmp / "truthset" / fish / f"{fish}.{ACC}.w1000.truth_cn.tsv.gz", "chrom\tstart\tend\thap1\thap2\tcn\n" + rows)
        write_gz(tmp / "truthset" / fish / f"{fish}.{ACC}.genes.truth_cn.tsv.gz",
                 "gene_id\tchrom\tstart\tend\thap1\thap2\tcn\nG1\tchr1\t10000\t20000\t2\t1\t3\nG2\tchr1\t0\t1000\t1\t1\t2\n")
        for set_name, noise in (("PRJX", 0.05), ("PRJX-ds2x", 0.6)):
            rng = np.random.default_rng(1)
            est = truth + rng.normal(0, noise, n)
            for t in (0, 20):
                d = tmp / "copynumber" / set_name / sample
                write_gz(d / f"{sample}.{ACC}.w1000.q{t}.cn.bed.gz", "#chrom\tstart\tend\tcn\tpass\n" +
                         "".join(f"chr1\t{i * 1000}\t{i * 1000 + 1000}\t{est[i]:.3f}\t1\n" for i in range(n)))
                write_gz(d / f"{sample}.{ACC}.genes.q{t}.cn.tsv.gz",
                         "gene_id\tchrom\tstart\tend\tdepth\tgc\tcn\nG1\tchr1\t10000\t20000\t9\t0.4\t2.9\n"
                         "G2\tchr1\t0\t1000\t6\t0.4\t2.0\n")
    # truvari output for one fish, one set, one caller
    tv = tmp / "validation" / "truvari" / "PRJX" / "F1" / "delly.DEL"
    rec = "chr1\t{p}\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-{n};END={e}\n"
    hdr = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    write_gz(tv / "tp-base.vcf.gz", hdr + rec.format(p=1, n=500, e=501) + rec.format(p=5, n=20000, e=20005))
    write_gz(tv / "fn.vcf.gz", hdr + rec.format(p=9, n=600, e=609))
    write_gz(tv / "tp-comp.vcf.gz", hdr + rec.format(p=1, n=510, e=511) + rec.format(p=5, n=19000, e=19005))
    write_gz(tv / "fp.vcf.gz", hdr)
    (tv / "summary.json").write_text("{}")


def test_run_validate(tmp_path):
    make_results(tmp_path)
    doc = run_validate(tmp_path, ACC, {"F1": "S1", "F2": "S2"}, "PRJX", [2],
                       ValidateParams(blocks=(1, 10), min_truth=1), log=lambda m: None)
    out = tmp_path / "validation"
    for name in ("depth_tier.tsv", "genes.tsv", "calls.tsv", "thresholds.tsv", "validation.json"):
        assert (out / name).exists()

    rows = {(r["fish"], r["depth"], r["tier"], r["block_kb"]): r for r in doc["depth_tier"]}
    full1 = rows[("F1", "full", "q0", 1)]
    assert full1["blocks"] == 40 and full1["truth_altered"] == 20
    assert full1["sensitivity"] == 1.0 and full1["fpr"] == 0.0
    noisy1 = rows[("F1", "2x", "q0", 1)]
    assert noisy1["fpr"] > 0                                 # 2x noise at 1 kb
    noisy10 = rows[("F1", "2x", "q0", 10)]
    assert noisy10["blocks"] == 4 and noisy10["fpr"] <= noisy1["fpr"]
    assert ("POOL2", "2x", "q20", 10) in rows

    genes = [g for g in doc["genes"] if g["fish"] == "F1" and g["depth"] == "full" and g["tier"] == "q0"][0]
    assert genes["blocks"] == 2 and genes["sensitivity"] == 1.0

    calls = {(c["caller"], c["class"], c["size_bin"]): c for c in doc["calls"]}
    small = calls[("delly", "DEL", "50bp-1kb")]
    assert (small["tp_base"], small["fn"], small["recall"]) == (1, 1, 0.5)
    assert calls[("delly", "DEL", "10-100kb")]["recall"] == 1.0
    assert calls[("delly", "DEL", "all")]["precision"] == 1.0

    thr = {(t["tier"], t["depth"], t["mapq"], t["caller"]): t["min_size"] for t in doc["thresholds"]}
    assert thr[("depth (individual)", "full", "q0", "copynumber")] == "1 kb"
    assert thr[("calls", "full", "", "delly")] == "10-100kb"
    assert json.loads((out / "validation.json").read_text())["sets"] == ["PRJX", "PRJX-ds2x"]



def test_thresholds_need_enough_truth(tmp_path):
    make_results(tmp_path)
    doc = run_validate(tmp_path, ACC, {"F1": "S1", "F2": "S2"}, "PRJX", [2],
                       ValidateParams(blocks=(1, 10), min_truth=30), log=lambda m: None)
    thr = {(t["tier"], t["depth"], t["mapq"], t["caller"]): t for t in doc["thresholds"]}
    ind = thr[("depth (individual)", "full", "q0", "copynumber")]
    assert ind["min_size"] == "1 kb" and ind["n_truth"] == 40      # 20 per fish, summed
    pool = thr[("depth (pseudo-pool)", "full", "q0", "copynumber")]
    assert pool["min_size"] == "too few truth blocks" and pool["n_truth"] is None
    assert thr[("calls", "full", "", "delly")]["min_size"] == "too few truth events"

def test_run_validate_needs_truth(tmp_path):
    with pytest.raises(ValidateError, match="truthset-cn"):
        run_validate(tmp_path, ACC, {"F1": "S1"}, "PRJX", [], log=lambda m: None)
