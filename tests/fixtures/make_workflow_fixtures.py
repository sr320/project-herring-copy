"""Write the tiny test inputs for workflows/reference and workflows/align -profile test.

Everything goes under results/test/ (git-ignored), so fixtures in the repo stay
untouched and the workflows can write into the test bundle freely:

* results/test/reference/TEST/   genome (2 x 30 kb, random), genes.bed, a
                                 minimal reference_provenance.json
* results/test/fixtures/raw/PRJTEST/  simulated reads
* results/test/fixtures/samplesheet.tsv

Samples:
  S1  two paired-end runs, from the reference as is
  S2  one paired-end run, from a genome carrying an extra copy of chr1:10000-14000,
      so its depth there should be about 1.5x (one of two haplotypes duplicated)
  S3  one single-end run

    python tests/fixtures/make_workflow_fixtures.py
"""
from __future__ import annotations

import gzip
import hashlib
import json
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "test"
READ_LEN, INSERT, DEPTH = 100, 300, 12
DUP = ("chr1", 10_000, 14_000)


def genome(rng: random.Random) -> dict[str, str]:
    return {c: "".join(rng.choice("ACGT") for _ in range(30_000)) for c in ("chr1", "chr2")}


def revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def simulate(haplotypes: list[dict[str, str]], rng, paired: bool, prefix: str):
    total = sum(len(s) for s in haplotypes[0].values())
    n = total * DEPTH // (2 * READ_LEN if paired else READ_LEN)
    seqs = [(c, s) for h in haplotypes for c, s in h.items()]
    weights = [len(s) for _, s in seqs]
    r1, r2 = [], []
    for i in range(n):
        _, s = rng.choices(seqs, weights)[0]
        start = rng.randrange(0, len(s) - INSERT)
        frag = s[start:start + INSERT]
        if rng.random() < 0.5:
            frag = revcomp(frag)
        r1.append((f"@{prefix}.{i}/1", frag[:READ_LEN]))
        r2.append((f"@{prefix}.{i}/2", revcomp(frag)[:READ_LEN]))
    return (r1, r2) if paired else (r1, None)


def write_fastq(reads, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for name, seq in reads:
            fh.write(f"{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    return hashlib.md5(path.read_bytes()).hexdigest()


def main() -> None:
    rng = random.Random(7)
    ref = genome(rng)
    bundle = OUT / "reference" / "TEST"
    (bundle / "features").mkdir(parents=True, exist_ok=True)
    fasta = bundle / "genomic.fna"
    fasta.write_text("".join(f">{c} test\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n"
                             for c, s in ref.items()))
    (bundle / "features" / "genes.bed").write_text(
        "chr1\t2000\t6000\t101\tprotein_coding\t+\n"
        "chr1\t10500\t13500\t102\tprotein_coding\t-\n"
        "chr2\t5000\t9000\t103\tprotein_coding\t+\n")
    sha = hashlib.sha256(fasta.read_bytes()).hexdigest()
    (bundle / "reference_provenance.json").write_text(json.dumps(
        {"bundle": "TEST", "files": [{"file": "genomic.fna", "sha256": sha}]}, indent=2) + "\n")

    c, s, e = DUP
    dup = dict(ref)
    dup[c] = ref[c][:e] + ref[c][s:e] + ref[c][e:]

    raw = OUT / "fixtures" / "raw" / "PRJTEST"
    runs = [("S1", "RUN1A", [ref, ref], True), ("S1", "RUN1B", [ref, ref], True),
            ("S2", "RUN2", [ref, dup], True), ("S3", "RUN3", [ref, ref], False)]
    rows = ["sample_id\tsample_accession\tbioproject\trun_accession\tlayout\tfastq_1\tfastq_2\tmd5_1\tmd5_2\tread_count"]
    for sample, run, haps, paired in runs:
        r1, r2 = simulate(haps, rng, paired, run)
        if paired:
            m1 = write_fastq(r1, raw / f"{run}_1.fastq.gz")
            m2 = write_fastq(r2, raw / f"{run}_2.fastq.gz")
            rows.append(f"{sample}\tSAM{sample}\tPRJTEST\t{run}\tPAIRED\t{run}_1.fastq.gz\t{run}_2.fastq.gz\t{m1}\t{m2}\t{len(r1)}")
        else:
            m1 = write_fastq(r1, raw / f"{run}.fastq.gz")
            rows.append(f"{sample}\tSAM{sample}\tPRJTEST\t{run}\tSINGLE\t{run}.fastq.gz\t\t{m1}\t\t{len(r1)}")
    (OUT / "fixtures" / "samplesheet.tsv").write_text("\n".join(rows) + "\n")

    # Phase 2 validation (docs/validation.md): two "haplotype assemblies" per
    # fish, F1 = sample S1 and F2 = sample S2, F2's hap2 carrying the duplication.
    hapdir = OUT / "fixtures" / "truthset"
    hapdir.mkdir(parents=True, exist_ok=True)
    vrows = ["fish\tbiosample\tillumina\tsample_id\thap1\thap2"]
    for fish, sample, haps in (("F1", "S1", [ref, ref]), ("F2", "S2", [ref, dup])):
        paths = []
        for i, h in enumerate(haps, 1):
            path = hapdir / f"{fish}.hap{i}.fna.gz"
            with gzip.open(path, "wt") as fh:
                fh.write("".join(f">{fish}_h{i}_{c}\n{seq}\n" for c, seq in h.items()))
            paths.append(str(path))
        vrows.append(f"{fish}\tSAM{sample}\ttrue\t{sample}\t{paths[0]}\t{paths[1]}")
    (OUT / "fixtures" / "validation.tsv").write_text("\n".join(vrows) + "\n")
    print(f"Wrote test bundle {bundle}, {len(runs)} runs under {raw} and 2 truth-set fish under {hapdir}")


if __name__ == "__main__":
    main()
