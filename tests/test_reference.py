"""Offline tests for `herring fetch-reference` (src/herring/reference.py)."""
from __future__ import annotations

import gzip
import hashlib
import json
import shutil
from pathlib import Path

import pytest

from herring.reference import (
    ReferenceError,
    accession_dir_url,
    check_bundle,
    fetch_bundle,
    plan_bundle,
    resolve_assembly,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
FASTA = ">chr1 test\nACGTACGTAC\nGT\n>chr2\nNNNNACGT\n"
GTF = ("#gtf-version 2.2\n#!annotation-source NCBI RefSeq GCF_040183275.1-RS_2026_11\n"
       'chr1\tGnomon\tgene\t2\t9\t.\t+\t.\tgene_id "G1"; db_xref "GeneID:11"; gene "abc1"; description "ABC one"; gene_biotype "protein_coding";\n'
       'chr1\tGnomon\texon\t2\t5\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; db_xref "GeneID:11";\n'
       'chr1\tGnomon\texon\t2\t5\t.\t+\t.\tgene_id "G1"; transcript_id "T2"; db_xref "GeneID:11";\n'
       'chr2\tGnomon\tgene\t1\t4\t.\t-\t.\tgene_id "G2"; db_xref "GeneID:22"; gene_biotype "lncRNA";\n')


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    (r / "data" / "reference").mkdir(parents=True)
    shutil.copy(REPO_ROOT / "data" / "reference" / "genome_assemblies.yaml", r / "data" / "reference")
    return r


class FakeNCBI:
    def __init__(self, folder: str, files: dict[str, str]):
        self.parent = accession_dir_url(folder.split("_")[0] + "_" + folder.split("_")[1])
        self.base = f"{self.parent}{folder}/"
        self.blobs = {f"{folder}{suffix}": gzip.compress(text.encode()) for suffix, text in files.items()}
        self.listing = f'<a href="{folder}/">{folder}/</a>'
        self.downloads = []

    def md5s(self, corrupt: str | None = None) -> str:
        return "".join(f"{'0' * 32 if n == corrupt else hashlib.md5(b).hexdigest()}  ./{n}\n"
                       for n, b in self.blobs.items()) + "abc  ./other.txt\n"

    def get_text(self, url, corrupt=None):
        if url == self.parent:
            return self.listing
        assert url == f"{self.base}md5checksums.txt", url
        return self.md5s(corrupt)

    def download(self, url, dest):
        self.downloads.append(url)
        Path(dest).write_bytes(self.blobs[url.rsplit("/", 1)[-1]])


def test_resolve_default_and_by_id(repo):
    assert resolve_assembly(repo)["assembly_id"] == "Ch_v3.1"
    assert resolve_assembly(repo, "GCA_056790095.1")["assembly_id"] == "Clupal_KotzSound"
    with pytest.raises(ReferenceError):
        resolve_assembly(repo, "nope")


def test_fetch_annotated_bundle(repo, tmp_path):
    ncbi = FakeNCBI("GCF_040183275.1_Ch_v3.1", {"_genomic.fna.gz": FASTA, "_genomic.gtf.gz": GTF})
    dest = tmp_path / "bundle"
    prov = fetch_bundle(repo, dest=dest, get_text=ncbi.get_text, download=ncbi.download, today="2026-11-28")
    assert (dest / "chrom.sizes").read_text() == "chr1\t12\nchr2\t8\n"
    assert (dest / "features" / "genes.bed").read_text() == (
        "chr1\t1\t9\t11\tprotein_coding\t+\nchr2\t0\t4\t22\tlncRNA\t-\n")
    assert (dest / "features" / "exons.bed").read_text() == "chr1\t1\t5\t11\t.\t+\n"   # de-duplicated
    assert "11\tabc1\tABC one\tprotein_coding\tchr1\t1\t9\t+" in (dest / "gene_info.tsv").read_text()
    assert prov["annotation_release_matches_registry"] is True
    assert prov["feature_counts"] == {"genes": 2, "exons": 1}
    assert check_bundle(dest) == []

    # A re-run reuses what matches NCBI's MD5.
    ncbi.downloads.clear()
    fetch_bundle(repo, dest=dest, get_text=ncbi.get_text, download=ncbi.download)
    assert ncbi.downloads == []

    (dest / "features" / "genes.bed").write_text("changed\n")
    assert check_bundle(dest) == ["features/genes.bed: SHA-256 differs from reference_provenance.json"]


def test_genbank_assembly_is_genome_only(repo, tmp_path):
    ncbi = FakeNCBI("GCA_056790095.1_Clupal_KotzSound", {"_genomic.fna.gz": FASTA})
    plan = plan_bundle(repo, "Clupal_KotzSound", get_text=ncbi.get_text)
    assert [f["local"] for f in plan["files"]] == ["genomic.fna"]
    dest = tmp_path / "kotz"
    prov = fetch_bundle(repo, "Clupal_KotzSound", dest=dest, get_text=ncbi.get_text, download=ncbi.download)
    assert not prov["annotated"] and prov["annotation_release_matches_registry"] is None
    assert not (dest / "features").exists()
    assert check_bundle(dest) == []


def test_bad_md5_is_deleted_and_raises(repo, tmp_path):
    ncbi = FakeNCBI("GCF_040183275.1_Ch_v3.1", {"_genomic.fna.gz": FASTA, "_genomic.gtf.gz": GTF})

    def get_text(url):
        return ncbi.get_text(url, corrupt="GCF_040183275.1_Ch_v3.1_genomic.fna.gz")

    with pytest.raises(ReferenceError, match="does not match NCBI"):
        fetch_bundle(repo, dest=tmp_path / "b", get_text=get_text, download=ncbi.download)
    assert not (tmp_path / "b" / "GCF_040183275.1_Ch_v3.1_genomic.fna.gz").exists()


def test_release_mismatch_is_reported(repo, tmp_path):
    gtf = GTF.replace("RS_2026_11", "RS_2027_01")
    ncbi = FakeNCBI("GCF_040183275.1_Ch_v3.1", {"_genomic.fna.gz": FASTA, "_genomic.gtf.gz": gtf})
    dest = tmp_path / "b"
    prov = fetch_bundle(repo, dest=dest, get_text=ncbi.get_text, download=ncbi.download)
    assert prov["annotation_release_matches_registry"] is False
    assert any("does not name the registered release" in p for p in check_bundle(dest))
    assert json.loads((dest / "reference_provenance.json").read_text())["gtf_header"]["annotation-source"].endswith("RS_2027_01")
