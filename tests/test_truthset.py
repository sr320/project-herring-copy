import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

from herring.copynumber import Windows
from herring.truthset import (
    TruthParams,
    TruthSetError,
    contained,
    count_copies,
    covered_fraction,
    fetch_truthset,
    load_truthset,
    read_validation_sheet,
    redundant_contigs,
    resolved_intervals,
    truth_for_fish,
    window_key,
    write_validation_sheet,
)

REPO = Path(__file__).resolve().parents[1]
P = TruthParams(window_size=1000, max_bridge=5000, min_block_mapq=5)


def gz(path: Path, lines: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write("".join(line + "\n" for line in lines))
    return path


def paf(q, qlen, qs, qe, t, ts, matches, alen, tlen=None):
    te = ts + (qe - qs if tlen is None else tlen)
    return "\t".join(map(str, [q, qlen, qs, qe, "+", t, 10_000_000, ts, te, matches, alen, 60]))


# ---------------------------------------------------------------- registry

def test_registry_has_twelve_illumina_fish_with_two_haplotypes():
    doc = load_truthset(REPO)
    fish = doc["fish"]
    assert len(fish) == 14
    assert sum(f["illumina"] for f in fish) == 12
    accs = [f[h] for f in fish for h in ("hap1", "hap2")]
    assert len(set(accs)) == 28 and all(a.startswith("GCA_0463") for a in accs)


# ---------------------------------------------------------------- resolved intervals

def test_blocks_of_one_contig_bridge_small_gaps_only(tmp_path):
    bed = gz(tmp_path / "b.bed.gz", [
        "chr1\t0\t10000\tctgA\t60\t+",
        "chr1\t13000\t20000\tctgA\t60\t+",     # 3 kb gap, same contig: deletion, bridged
        "chr1\t30000\t40000\tctgA\t60\t+",     # 10 kb gap > max_bridge: not bridged
        "chr1\t50000\t60000\tctgB\t60\t+",
        "chr1\t61000\t70000\tctgC\t60\t+",     # different contig: the 1 kb between stays unresolved
        "chr1\t80000\t90000\tctgD\t1\t+",      # low MAPQ: ignored
        "chr1\t100000\t101000\tctgE\t60\t+",
        "chr1\t102000\t103000\tctgE\t60\t-",   # same contig, other strand: not bridged
    ])
    res = resolved_intervals(bed, P)
    s, e = res["chr1"]
    assert list(zip(s.tolist(), e.tolist(), strict=True)) == [(0, 20000), (30000, 40000), (50000, 60000), (61000, 70000),
                                                                 (100000, 101000), (102000, 103000)]
    starts = np.array([0, 10000, 12000, 20000, 25000, 60000, 80000])
    ends = starts + 1000
    assert contained(res, "chr1", starts, ends).tolist() == [True, True, True, False, False, False, False]
    assert not contained(res, "chr2", starts, ends).any()


# ---------------------------------------------------------------- copies

def test_count_copies_filters_and_merges_loci(tmp_path):
    w = "w|chr1:1-1000"
    p = gz(tmp_path / "c.paf.gz", [
        paf(w, 1000, 0, 1000, "h1", 100, 1000, 1000),      # copy 1
        paf(w, 1000, 0, 1000, "h1", 300, 990, 1000),       # same locus (within 500 bp): not a new copy
        paf(w, 1000, 0, 1000, "h1", 50_000, 980, 1000),    # copy 2
        paf(w, 1000, 0, 1000, "h2", 100, 999, 1000),       # copy 3, other sequence
        paf(w, 1000, 0, 400, "h1", 90_000, 400, 400),      # covers 40 %: no (needs a majority)
        paf(w, 1000, 0, 1000, "h1", 120_000, 900, 1000),   # 90 % identity: no
        paf("g|G1", 5000, 0, 4200, "h1", 7000, 4200, 4200),  # gene at 84 % coverage: yes (>= 0.8)
    ])
    c = count_copies(p, P)
    assert c["w"]["chr1:1-1000"] == 3          # keyed without the w| prefix
    assert c["g"]["G1"] == 1
    with pytest.raises(TruthSetError):
        count_copies(gz(tmp_path / "bad.paf.gz", [paf("x", 10, 0, 10, "h", 0, 10, 10)]), P)


def test_count_copies_split_hits_indels_and_repeats(tmp_path):
    w, v, r = "w|chr1:1-1000", "w|chr1:1001-2000", "w|chr1:2001-3000"
    rows = [
        # split at an indel: two hits at one locus together cover the window
        paf(w, 1000, 0, 560, "h1", 10_000, 558, 560),
        paf(w, 1000, 620, 1000, "h1", 10_620, 379, 380),
        # 60 bp insertion in the haplotype: identity over the shorter span
        paf(v, 1000, 0, 1000, "h1", 20_000, 995, 1060, tlen=1060),
    ]
    rows += [paf(r, 1000, 0, 1000, "h1", 100_000 * (i + 1), 1000, 1000) for i in range(P.copies_max + 1)]
    c = count_copies(gz(tmp_path / "s.paf.gz", rows), P)
    assert c["w"]["chr1:1-1000"] == 1
    assert c["w"]["chr1:1001-2000"] == 1
    assert "chr1:2001-3000" in c["sat"]["w"] and "chr1:1-1000" not in c["sat"]["w"]


def test_covered_fraction():
    iv = {"chr1": (np.array([100, 500]), np.array([300, 600]))}
    f = covered_fraction(iv, "chr1", np.array([0, 200, 250, 700]), np.array([100, 600, 550, 800]))
    assert f.round(4).tolist() == [0.0, 0.5, 0.3333, 0.0]          # [250,550): 50 + 50 of 300
    assert covered_fraction(iv, "chr2", np.array([0]), np.array([10])).tolist() == [0.0]


def test_count_copies_gene_pieces_one_locus_tandem_copies_two(tmp_path):
    g, t = "g|LONG", "g|TAND"
    rows = [
        # a 30 kb gene aligned in three pieces, a 2 kb intronic deletion between two
        paf(g, 30_000, 0, 10_000, "h1", 500_000, 9990, 10_000),
        paf(g, 30_000, 10_000, 20_000, "h1", 510_000, 9990, 10_000),
        paf(g, 30_000, 22_000, 30_000, "h1", 520_000, 7990, 8000),
        # a 5 kb gene duplicated in tandem: two copies, end to end
        paf(t, 5000, 0, 5000, "h1", 800_000, 5000, 5000),
        paf(t, 5000, 0, 5000, "h1", 805_000, 4990, 5000),
    ]
    c = count_copies(gz(tmp_path / "g.paf.gz", rows), P)
    assert c["g"]["LONG"] == 1
    assert c["g"]["TAND"] == 2


# ---------------------------------------------------------------- one fish end to end

def windows(n=10):
    start = np.arange(n) * 1000
    return Windows(["chr1"] * n, start, start + 1000, np.full(n, 0.4), np.zeros(n), np.ones(n), {"chr1": n * 1000})


def test_redundant_contigs_shorter_overlapping_contigs_set_aside(tmp_path):
    bed = gz(tmp_path / "b.bed.gz", [
        "chr1\t0\t10000\tbig\t60\t+",
        "chr1\t2000\t4000\thaplotig\t0\t+",          # wholly inside big, any MAPQ
        "chr1\t9000\t15000\toverlap\t60\t+",         # 1 kb of 6 covered: kept
        "chr1\t9500\t14500\tinner\t60\t+",           # inside overlap (a kept contig)
        "chr2\t0\t3000\tsplit\t60\t+",              # 3 kb on chr2, 1 kb of it in big: 25%
        "chr1\t500\t1500\tsplit\t60\t+",
    ])
    red = redundant_contigs(bed, P)
    assert red == {"haplotig": 2000, "inner": 5000}
    assert redundant_contigs(bed, TruthParams(redundant_cov=1.01)) == {}


def test_truth_for_fish_ignores_redundant_contigs(tmp_path):
    w = windows()
    d = tmp_path / "truthset" / "F1"
    acc = "TEST"
    # both haplotypes span windows 0-9 on one contig; hap1 also has a 2 kb
    # haplotig over windows 2-3, which carries a second copy of each.
    blocks = {1: ["chr1\t0\t10000\tc1\t60\t+", "chr1\t2000\t4000\tdup\t60\t+"],
              2: ["chr1\t0\t10000\tc9\t60\t+"]}
    keys = [window_key("chr1", i * 1000, i * 1000 + 1000) for i in range(10)]
    for h, rows in blocks.items():
        gz(d / f"F1.hap{h}.{acc}.blocks.bed.gz", rows)
        gz(d / f"F1.hap{h}.{acc}.aligned.bed.gz", rows)
        contig = "c1" if h == 1 else "c9"
        hits = [paf(f"w|{k}", 1000, 0, 1000, contig, i * 1000, 1000, 1000) for i, k in enumerate(keys)]
        if h == 1:
            hits += [paf(f"w|{keys[i]}", 1000, 0, 1000, "dup", (i - 2) * 1000, 1000, 1000) for i in (2, 3)]
        gz(d / f"F1.hap{h}.{acc}.copies.paf.gz", hits)

    qc = truth_for_fish("F1", tmp_path / "truthset", acc, w, [], P)

    with gzip.open(d / f"F1.{acc}.w1000.truth_cn.tsv.gz", "rt") as fh:
        assert [r["cn"] for r in csv.DictReader(fh, delimiter="\t")] == ["2"] * 10
    assert qc["redundant_contigs_hap1"] == 1 and qc["redundant_bp_hap1"] == 2000
    assert qc["redundant_contigs_hap2"] == 0


def test_truth_for_fish(tmp_path):
    w = windows()
    d = tmp_path / "truthset" / "F1"
    acc = "TEST"
    # hap1 spans windows 0-9 (one contig, window 4 deleted inside a bridged gap;
    # window 6 aligned but its query not placed: unknown); hap2 spans windows
    # 0-6 only (contig ends), window 2 present twice.
    for h, rows in ((1, ["chr1\t0\t4000\tc1\t60\t+", "chr1\t5000\t10000\tc1\t60\t+"]),
                    (2, ["chr1\t0\t7000\tc9\t60\t+"])):
        gz(d / f"F1.hap{h}.{acc}.blocks.bed.gz", rows)
        gz(d / f"F1.hap{h}.{acc}.aligned.bed.gz", rows)
    keys = [window_key("chr1", i * 1000, i * 1000 + 1000) for i in range(10)]
    h1 = [paf(f"w|{k}", 1000, 0, 1000, "c1", i * 1000, 1000, 1000) for i, k in enumerate(keys) if i not in (4, 6)]
    h2 = [paf(f"w|{k}", 1000, 0, 1000, "c9", i * 1000, 1000, 1000) for i, k in enumerate(keys) if i < 7]
    h2.append(paf(f"w|{keys[2]}", 1000, 0, 1000, "c9", 400_000, 1000, 1000))
    h1.append(paf("g|G1", 2000, 0, 2000, "c1", 1000, 2000, 2000))
    h2.append(paf("g|G1", 2000, 0, 2000, "c9", 1000, 2000, 2000))
    gz(d / f"F1.hap1.{acc}.copies.paf.gz", h1)
    gz(d / f"F1.hap2.{acc}.copies.paf.gz", h2)
    h1.append(paf("g|TRNA", 72, 0, 72, "c1", 3000, 72, 72))
    h2.append(paf("g|TRNA", 72, 0, 72, "c9", 3000, 72, 72))
    genes = [("chr1", 1000, 3000, "G1"), ("chr1", 8000, 9000, "G2"), ("chr1", 3000, 3072, "TRNA")]

    qc = truth_for_fish("F1", tmp_path / "truthset", acc, w, genes, P)

    with gzip.open(d / f"F1.{acc}.w1000.truth_cn.tsv.gz", "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    cn = [r["cn"] for r in rows]
    assert cn[:7] == ["2", "2", "3", "2", "1", "2", "NA"]    # dup in hap2 at 2; deletion in hap1 at 4; 6 unknown
    assert cn[7:] == ["NA", "NA", "NA"]                      # hap2 does not reach
    assert rows[4]["hap1"] == "0" and rows[8]["hap1"] == "1" and rows[8]["hap2"] == "NA"
    with gzip.open(d / f"F1.{acc}.genes.truth_cn.tsv.gz", "rt") as fh:
        g = {r["gene_id"]: r["cn"] for r in csv.DictReader(fh, delimiter="\t")}
    assert g == {"G1": "2", "G2": "NA", "TRNA": "NA"}            # TRNA: shorter than min_gene_len
    assert qc["windows_resolved_both"] == 6
    assert qc["windows_unplaced_hap1"] == 1
    assert qc["window_cn_spectrum"] == {"1": 1, "2": 4, "3": 1}
    assert json.loads((d / f"F1.{acc}.truth_qc.json").read_text())["fish"] == "F1"


# ---------------------------------------------------------------- fetch and sheet

def test_fetch_truthset_and_validation_sheet(tmp_path, monkeypatch):
    content = b">c1\nACGT\n"
    md5 = hashlib.md5(gzip.compress(content, mtime=0)).hexdigest()

    def get_text(url):
        if url.endswith("md5checksums.txt"):
            folder = url.rstrip("/").split("/")[-2]
            return f"{md5}  ./{folder}_genomic.fna.gz\n"
        acc = url.rstrip("/").split("/")
        a = "GCA_" + "".join(acc[-3:])
        return "".join(f'<a href="{a}.1_asm/">' for _ in range(1))

    def download(url, dest):
        dest.write_bytes(gzip.compress(content, mtime=0))

    manifest = fetch_truthset(REPO, ["BS1", "NSSH2"], dest=tmp_path / "ts", get_text=get_text, download=download)
    with manifest.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [(r["fish"], r["haplotype"]) for r in rows] == [("BS1", "hap1"), ("BS1", "hap2"),
                                                          ("NSSH2", "hap1"), ("NSSH2", "hap2")]
    assert all(Path(r["path"]).exists() for r in rows)

    sheet = tmp_path / "PRJNA1023520.tsv"
    sheet.write_text("sample_id\tsample_accession\trun_accession\nBS1x\tSAMN37661209\tSRR1\n")
    out = tmp_path / "validation.tsv"
    got = write_validation_sheet(REPO, [sheet], out, dest=tmp_path / "ts")
    assert [(r["fish"], r["sample_id"], r["illumina"]) for r in got] == [("BS1", "BS1x", "true"), ("NSSH2", "", "false")]
    assert len(read_validation_sheet(out)) == 2

    sheet.write_text("sample_id\tsample_accession\trun_accession\n")
    with pytest.raises(TruthSetError, match="BS1"):
        write_validation_sheet(REPO, [sheet], out, dest=tmp_path / "ts")


# ---------------------------------------------------------------- sv_normalise.awk

def test_sv_normalise_awk(tmp_path):
    vcf = "\n".join([
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "chr1\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2100",
        "chr1\t200\tx\tN\t<DUP:TANDEM>\t.\tPASS\tSVTYPE=DUP:TANDEM;SVLEN=5000",
        "chr1\t300\t.\tA\tACCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC\t.\tPASS\tSVTYPE=INS",
        "chr1\t400\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;LEFT_SVINSSEQ=ACGT",   # no length: dropped
        "chr1\t500\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-20;END=520",    # < 50: dropped
        "chr1\t600\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=9000",             # type dropped
    ]) + "\n"
    out = subprocess.run(["awk", "-F\t", "-v", "OFS=\t", "-v", "min=50", "-f", str(REPO / "assets" / "sv_normalise.awk")],
                         input=vcf, capture_output=True, text=True, check=True).stdout.splitlines()
    recs = [line.split("\t") for line in out if not line.startswith("#")]
    assert len(out) - len(recs) == 2
    assert [(r[2], r[7]) for r in recs] == [
        ("DEL_1", "SVTYPE=DEL;SVLEN=-2000;END=2100"),
        ("x", "SVTYPE=DUP;SVLEN=5000;END=5200"),
        ("INS_2", "SVTYPE=INS;SVLEN=58;END=300"),
    ]
