"""The CNV truth set from haplotype-resolved assemblies (PLAN.md 3.5, phase 2).

Three steps, the middle one in Nextflow:

1. ``herring fetch-truthset`` downloads every haplotype assembly listed in
   ``data/truthset.yaml`` from NCBI (MD5-checked, kept gzipped) into
   ``$HERRING_REFERENCE/truthset/<accession>/`` and writes ``truthset.tsv``
   there (fish, haplotype, accession, path). ``herring validation-sheet`` adds
   each fish's Illumina sample_id (by BioSample, from the align run's sample
   sheet) and writes ``samplesheets/validation.tsv``, which every validation
   workflow reads.
2. ``workflows/truthset`` aligns each haplotype to the reference (minimap2
   asm5), turns the alignments into reference intervals the haplotype spans
   (``<fish>.hap<N>.<ACC>.blocks.bed.gz``), maps every reference window and gene
   back to the haplotype to count its copies
   (``<fish>.hap<N>.<ACC>.copies.paf.gz``), and calls SVs from both haplotypes
   together with svim-asm (``<fish>.<ACC>.svim_asm.vcf.gz``).
3. ``herring truthset-cn`` (this module) turns blocks and copy hits into a
   diploid copy number per window and per gene:

   * **Redundant contigs** are set aside first. A contig whose reference span
     (its alignment blocks, any MAPQ) is at least ``redundant_cov`` covered by
     longer contigs of the same haplotype repeats sequence the haplotype
     already has: an unpurged haplotig or a duplicated assembly fragment, not
     an extra copy (short reads see two copies there). Its blocks, aligned
     sequence and copy hits are all ignored. Contigs are taken longest first
     (by aligned reference bases), so of two overlapping contigs the shorter
     one is set aside. A real duplication carried only on such a contig is lost
     with it; tandem copies within a contig still count.
   * A haplotype **resolves** a reference interval when one of its contigs
     aligns across it: inside an aligned block, or between two consecutive
     blocks of the same contig, on the same chromosome and strand, less than
     ``max_bridge`` apart (a deletion or divergent stretch in that haplotype).
     Contig ends and unassembled sequence are therefore not mistaken for
     deletions. The bridge is short (10 kb): blocks of one contig further apart
     are usually a contig that skips the stretch between, not one spanning it.
   * The **copies** of a window or gene in a haplotype are the loci it aligns to
     there. A locus is a set of hits on one haplotype sequence and strand that
     lie on one alignment diagonal (target minus query position), within
     ``max(locus_merge, query length / 2)``: pieces of one alignment split at
     indels or introns stay together, while tandem copies, a full copy length
     apart, do not. A locus counts if its hits together cover
     ``min_query_cov`` of the query. A hit's
     identity is matches over the shorter of its query and target spans, so
     indels do not count against it; it must be ``min_identity`` or better.
   * A query with more than ``copies_max`` hits in a haplotype is a repeat whose
     copies minimap2 truncated (``-N``): NA in that haplotype.
   * No copies is a deletion only if the haplotype's alignment has sequence
     over less than ``min_present`` of the interval (``aligned.bed.gz``,
     alignments split at deletions). Over aligned sequence, no copies means
     minimap2 could not place the query (repeats it cannot seed): NA.
   * Genes shorter than ``min_gene_len`` (tRNAs and the like) are too short to
     align as queries: NA.
   * Truth copy number = copies in hap1 + copies in hap2, where both haplotypes
     resolve the interval; NA otherwise. A window lost from a haplotype but
     resolved there counts 0 for it, a deletion.

Outputs, under ``$HERRING_RESULTS/truthset/<fish>/``:

    <fish>.<ACC>.w<W>.truth_cn.tsv.gz      chrom start end hap1 hap2 cn
    <fish>.<ACC>.genes.truth_cn.tsv.gz     gene_id chrom start end hap1 hap2 cn
    <fish>.<ACC>.truth_qc.json             resolved fractions, copy number spectrum
"""
from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from datetime import date, datetime, timezone
from pathlib import Path

import numpy as np
import yaml

from herring import __version__
from herring.checksums import md5_file
from herring.reference import (
    ReferenceError,
    _http_download,
    _http_get_text,
    accession_dir_url,
    default_bundle_dir,
    find_assembly_folder,
    parse_md5_listing,
)

TRUTHSET = Path("data") / "truthset.yaml"
MANIFEST = "truthset.tsv"
MANIFEST_COLUMNS = ["fish", "biosample", "illumina", "haplotype", "accession", "path", "ncbi_md5"]
SHEET_COLUMNS = ["fish", "biosample", "illumina", "sample_id", "hap1", "hap2"]


class TruthSetError(RuntimeError):
    pass


@dataclass(frozen=True)
class TruthParams:
    window_size: int = 1000
    max_bridge: int = 10_000         # longest gap between two blocks of one contig still called spanned
    min_block_mapq: int = 5
    min_query_cov: float = 0.5       # windows (a copy has most of the window); genes use min_gene_cov
    min_gene_cov: float = 0.8
    min_identity: float = 0.95
    locus_merge: int = 500           # least diagonal tolerance for hits of one locus (also query length / 2)
    min_present: float = 0.5         # aligned fraction above which no copies is unknown, not a deletion
    min_gene_len: int = 1000
    copies_max: int = 50             # workflows/truthset's minimap2 -N: more hits than this is a truncated repeat
    redundant_cov: float = 0.8       # a contig this much covered by longer contigs of its haplotype is set aside


# ---------------------------------------------------------------- registry and fetch

def load_truthset(repo: Path) -> dict:
    doc = yaml.safe_load((Path(repo) / TRUTHSET).read_text())
    seen = set()
    for f in doc["fish"]:
        for k in ("fish", "biosample", "hap1", "hap2"):
            if not f.get(k):
                raise TruthSetError(f"{TRUTHSET}: {f} has no {k}")
        if f["fish"] in seen:
            raise TruthSetError(f"{TRUTHSET}: fish {f['fish']} listed twice")
        seen.add(f["fish"])
    return doc


def truthset_dir(repo: Path) -> Path:
    return default_bundle_dir(repo, "truthset")


def plan_truthset(repo: Path, fish: list[str] | None = None, *, get_text=_http_get_text) -> list[dict]:
    """One row per haplotype assembly: NCBI URL and MD5 of its genomic.fna.gz."""
    doc = load_truthset(repo)
    wanted = set(fish or [])
    unknown = wanted - {f["fish"] for f in doc["fish"]}
    if unknown:
        raise TruthSetError(f"not in {TRUTHSET}: {sorted(unknown)}")
    rows = []
    for f in doc["fish"]:
        if wanted and f["fish"] not in wanted:
            continue
        for hap in ("hap1", "hap2"):
            acc = f[hap]
            parent = accession_dir_url(acc)
            folder = find_assembly_folder(get_text(parent), acc)
            base = f"{parent}{folder}/"
            remote = f"{folder}_genomic.fna.gz"
            md5s = parse_md5_listing(get_text(f"{base}md5checksums.txt"))
            if remote not in md5s:
                raise TruthSetError(f"{remote} is not listed in {base}md5checksums.txt")
            rows.append({"fish": f["fish"], "biosample": f["biosample"], "illumina": bool(f.get("illumina")),
                         "haplotype": hap, "accession": acc, "remote": remote, "url": f"{base}{remote}",
                         "ncbi_md5": md5s[remote]})
    return rows


def fetch_truthset(repo: Path, fish: list[str] | None = None, *, dest: Path | None = None,
                   get_text=_http_get_text, download=_http_download, log=lambda m: None) -> Path:
    """Download (or reuse) every haplotype assembly, verify its MD5, write truthset.tsv."""
    dest = Path(dest) if dest else truthset_dir(repo)
    plan = plan_truthset(repo, fish, get_text=get_text)
    out = []
    for r in plan:
        d = dest / r["accession"]
        d.mkdir(parents=True, exist_ok=True)
        gz = d / r["remote"]
        if gz.exists() and md5_file(gz) == r["ncbi_md5"]:
            log(f"reuse    {r['fish']} {r['haplotype']} {r['remote']}")
        else:
            log(f"download {r['fish']} {r['haplotype']} {r['url']}")
            download(r["url"], gz)
            got = md5_file(gz)
            if got != r["ncbi_md5"]:
                gz.unlink(missing_ok=True)
                raise TruthSetError(f"{r['remote']}: MD5 {got} does not match NCBI's {r['ncbi_md5']}; deleted, re-run")
        (d / "provenance.json").write_text(json.dumps(
            {"accession": r["accession"], "fish": r["fish"], "haplotype": r["haplotype"], "source_url": r["url"],
             "ncbi_md5": r["ncbi_md5"], "fetched": date.today().isoformat(),
             "fetcher": "herring fetch-truthset"}, indent=2) + "\n")
        out.append({**r, "path": str(gz.resolve())})
    # Keep rows for fish fetched earlier and not named this time.
    manifest = dest / MANIFEST
    keep = []
    if fish and manifest.exists():
        with manifest.open() as fh:
            keep = [x for x in csv.DictReader(fh, delimiter="\t") if x["fish"] not in set(fish)]
    rows = keep + [{c: (str(r[c]).lower() if c == "illumina" else r[c]) for c in MANIFEST_COLUMNS} for r in out]
    rows.sort(key=lambda x: (x["fish"], x["haplotype"]))
    with manifest.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, MANIFEST_COLUMNS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    return manifest


def sample_ids_by_biosample(samplesheets: list[Path]) -> dict[str, str]:
    """sample_accession -> sample_id from align sample sheets (samplesheets/*.tsv, runs/*/samplesheet.tsv)."""
    out = {}
    for path in samplesheets:
        with Path(path).open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                acc, sid = r.get("sample_accession"), r.get("sample_id")
                if acc and sid:
                    if out.get(acc, sid) != sid:
                        raise TruthSetError(f"{acc} is sample {out[acc]} in one sheet and {sid} in {path}")
                    out[acc] = sid
    return out


def write_validation_sheet(repo: Path, samplesheets: list[Path], out: Path, *, dest: Path | None = None) -> list[dict]:
    """samplesheets/validation.tsv: fish, Illumina sample_id and both haplotype paths."""
    doc = load_truthset(repo)
    manifest = (Path(dest) if dest else truthset_dir(repo)) / MANIFEST
    if not manifest.exists():
        raise TruthSetError(f"{manifest} missing: run `herring fetch-truthset` first")
    with manifest.open() as fh:
        paths = {(r["fish"], r["haplotype"]): r["path"] for r in csv.DictReader(fh, delimiter="\t")}
    ids = sample_ids_by_biosample(samplesheets)
    rows = []
    for f in doc["fish"]:
        if (f["fish"], "hap1") not in paths or (f["fish"], "hap2") not in paths:
            continue
        sid = ids.get(f["biosample"], "") if f.get("illumina") else ""
        if f.get("illumina") and not sid:
            raise TruthSetError(f"{f['fish']} ({f['biosample']}) is in no sample sheet given; "
                                f"pass the {doc['illumina_bioproject']} align sheet")
        rows.append({"fish": f["fish"], "biosample": f["biosample"], "illumina": str(bool(f.get("illumina"))).lower(),
                     "sample_id": sid, "hap1": paths[(f["fish"], "hap1")], "hap2": paths[(f["fish"], "hap2")]})
    if not rows:
        raise TruthSetError("no fish with both haplotypes fetched")
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, SHEET_COLUMNS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    return rows


def read_validation_sheet(path: Path) -> list[dict]:
    with Path(path).open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    missing = set(SHEET_COLUMNS) - set(rows[0] if rows else {})
    if missing or not rows:
        raise TruthSetError(f"{path}: not a validation sheet (missing {sorted(missing) or 'rows'})")
    return rows


# ---------------------------------------------------------------- resolved intervals

def merge_intervals(iv: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    if not iv:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    iv = sorted(iv)
    starts, ends = [iv[0][0]], [iv[0][1]]
    for s, e in iv[1:]:
        if s <= ends[-1]:
            ends[-1] = max(ends[-1], e)
        else:
            starts.append(s)
            ends.append(e)
    return np.array(starts, dtype=np.int64), np.array(ends, dtype=np.int64)


def redundant_contigs(blocks_bed: Path, p: TruthParams) -> dict[str, int]:
    """Contigs of one haplotype set aside as redundant: {contig: aligned reference bases}.

    Contigs are taken longest first (aligned reference bases, then name); one is
    redundant when longer, kept contigs already cover ``redundant_cov`` of its
    reference span.
    """
    by_contig: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    with _open(blocks_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            by_contig[f[3]].append((f[0], int(f[1]), int(f[2])))
    spans = {}
    for contig, iv in by_contig.items():
        per = defaultdict(list)
        for c, s, e in iv:
            per[c].append((s, e))
        spans[contig] = {c: merge_intervals(x) for c, x in per.items()}
    size = {k: sum(int((e - s).sum()) for s, e in v.values()) for k, v in spans.items()}
    kept: dict[str, list[tuple[int, int]]] = defaultdict(list)
    kept_merged: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    out = {}
    for contig in sorted(spans, key=lambda k: (-size[k], k)):
        covered = 0
        for c, (s, e) in spans[contig].items():
            if c in kept_merged:
                covered += float(((e - s) * covered_fraction(kept_merged, c, s, e)).sum())
        if size[contig] and covered >= p.redundant_cov * size[contig]:
            out[contig] = size[contig]
            continue
        for c, (s, e) in spans[contig].items():
            kept[c].extend(zip(s.tolist(), e.tolist(), strict=True))
            kept_merged[c] = merge_intervals(kept[c])
    return out


def resolved_intervals(blocks_bed: Path, p: TruthParams, skip=frozenset()) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Reference intervals one haplotype spans: its alignment blocks plus bridged gaps.

    ``blocks_bed`` is ``bedtools bamtobed`` of the haplotype's primary and
    supplementary alignments: chrom start end contig mapq strand. Contigs in
    ``skip`` (redundant) are ignored.
    """
    by_pair: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    with _open(blocks_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or int(f[4]) < p.min_block_mapq or f[3] in skip:
                continue
            by_pair[(f[0], f[3], f[5] if len(f) > 5 else ".")].append((int(f[1]), int(f[2])))
    per_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for (chrom, _contig, _strand), iv in by_pair.items():
        iv.sort()
        cur_s, cur_e = iv[0]
        for s, e in iv[1:]:
            if s - cur_e <= p.max_bridge:            # same contig on both sides: spanned
                cur_e = max(cur_e, e)
            else:
                per_chrom[chrom].append((cur_s, cur_e))
                cur_s, cur_e = s, e
        per_chrom[chrom].append((cur_s, cur_e))
    return {c: merge_intervals(iv) for c, iv in per_chrom.items()}


def aligned_intervals(aligned_bed: Path, p: TruthParams, skip=frozenset()) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Merged reference intervals where one haplotype has aligned sequence (MAPQ >= min_block_mapq),
    contigs in ``skip`` aside."""
    per_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with _open(aligned_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or int(f[4]) < p.min_block_mapq or f[3] in skip:
                continue
            per_chrom[f[0]].append((int(f[1]), int(f[2])))
    return {c: merge_intervals(iv) for c, iv in per_chrom.items()}


def covered_fraction(iv: dict, chrom: str, start: np.ndarray, end: np.ndarray) -> np.ndarray:
    """Fraction of each [start, end) covered by chrom's merged intervals."""
    start, end = np.asarray(start, dtype=np.int64), np.asarray(end, dtype=np.int64)
    if chrom not in iv or not len(iv[chrom][0]):
        return np.zeros(len(start))
    s, e = iv[chrom]
    cum = np.concatenate([[0], np.cumsum(e - s)])

    def below(x):                       # covered bases < x
        i = np.searchsorted(s, x, side="right") - 1
        inside = np.where(i >= 0, np.clip(x - s[np.maximum(i, 0)], 0, (e - s)[np.maximum(i, 0)]), 0)
        return np.where(i >= 0, cum[np.maximum(i, 0)] + inside, 0)

    return (below(end) - below(start)) / np.maximum(end - start, 1)


def contained(resolved: dict, chrom: str, start: np.ndarray, end: np.ndarray) -> np.ndarray:
    """True where [start, end) lies wholly inside one resolved interval of chrom."""
    if chrom not in resolved:
        return np.zeros(len(start), dtype=bool)
    rs, re_ = resolved[chrom]
    if not len(rs):
        return np.zeros(len(start), dtype=bool)
    i = np.searchsorted(rs, start, side="right") - 1
    ok = i >= 0
    out = np.zeros(len(start), dtype=bool)
    out[ok] = re_[i[ok]] >= end[ok]
    return out


# ---------------------------------------------------------------- copies

def parse_query(name: str) -> tuple[str, str]:
    """``w|chrom:start-end`` or ``g|gene_id`` -> (kind, key)."""
    kind, _, key = name.partition("|")
    if kind not in ("w", "g") or not key:
        raise TruthSetError(f"unexpected query name {name!r} in copies PAF")
    return kind, key


def count_copies(paf: Path, p: TruthParams, skip=frozenset()) -> dict:
    """Copies of each window and gene in one haplotype; hits on contigs in ``skip`` are ignored.

    {'w': Counter(window key -> copies), 'g': Counter(gene_id -> copies),
     'sat': {'w': set(keys), 'g': set(gene_ids)}}: queries with more than
    ``copies_max`` hits, whose copy count is unknown.
    """
    hits: dict[tuple[str, str], list[tuple[str, int, int, int]]] = defaultdict(list)   # (seq+strand, diagonal, qs, qe)
    nhits: Counter = Counter()
    qlens: dict[tuple[str, str], int] = {}
    with _open(paf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 12:
                continue
            kind, key = parse_query(f[0])
            nhits[(kind, key)] += 1
            if f[5] in skip:
                continue
            qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
            ts, te, matches = int(f[7]), int(f[8]), int(f[9])
            span = min(qe - qs, te - ts)
            if not qlen or span <= 0 or matches / span < p.min_identity:
                continue
            qlens[(kind, key)] = qlen
            diag = ts - qs if f[4] == "+" else ts + qe
            hits[(kind, key)].append((f[5] + f[4], diag, qs, qe))
    out: dict = {"w": Counter(), "g": Counter(), "sat": {"w": set(), "g": set()}}
    for (kind, key), n in nhits.items():
        if n > p.copies_max:
            out["sat"][kind].add(key)
    for (kind, key), hs in hits.items():
        qlen = qlens[(kind, key)]
        need = (p.min_query_cov if kind == "w" else p.min_gene_cov) * qlen
        tol = max(p.locus_merge, qlen // 2)
        n = 0
        for seq in {h[0] for h in hs}:
            th = sorted((h for h in hs if h[0] == seq), key=lambda h: h[1])
            locus = [th[0]]
            for h in th[1:] + [None]:
                if h is not None and h[1] - locus[-1][1] <= tol:
                    locus.append(h)
                    continue
                if _union_len([(x[2], x[3]) for x in locus]) >= need:
                    n += 1
                if h is not None:
                    locus = [h]
        if n:
            out[kind][key] = n
    return out


def _union_len(iv: list[tuple[int, int]]) -> int:
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(iv):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    return total + (cur_e - cur_s if cur_e is not None else 0)


# ---------------------------------------------------------------- per fish

def window_key(chrom: str, start: int, end: int) -> str:
    """The query name workflows/truthset gives a window (samtools faidx region, 1-based)."""
    return f"{chrom}:{start + 1}-{end}"


def fish_outputs(out_dir: Path, fish: str, acc: str, p: TruthParams) -> dict[str, Path]:
    d = out_dir / fish
    return {"dir": d,
            "windows": d / f"{fish}.{acc}.w{p.window_size}.truth_cn.tsv.gz",
            "genes": d / f"{fish}.{acc}.genes.truth_cn.tsv.gz",
            "qc": d / f"{fish}.{acc}.truth_qc.json"}


def fish_inputs(truth_dir: Path, fish: str, acc: str) -> dict[str, Path]:
    d = truth_dir / fish
    return {f"{k}{h}": d / f"{fish}.hap{h}.{acc}.{k}.{'paf' if k == 'copies' else 'bed'}.gz"
            for h in (1, 2) for k in ("blocks", "aligned", "copies")}


def truth_for_fish(fish: str, truth_dir: Path, acc: str, windows, genes: list[tuple], p: TruthParams) -> dict:
    """Write one fish's truth tables; return its QC dict. ``windows`` is copynumber.Windows."""
    ins = fish_inputs(truth_dir, fish, acc)
    missing = [str(v) for v in ins.values() if not v.exists()]
    if missing:
        raise TruthSetError(f"{fish}: missing {missing[:2]}; run workflows/truthset")
    outs = fish_outputs(truth_dir, fish, acc, p)
    slices = windows.chrom_slices()
    hap = {}
    for h in (1, 2):
        red = redundant_contigs(ins[f"blocks{h}"], p)
        res = resolved_intervals(ins[f"blocks{h}"], p, skip=red)
        ali = aligned_intervals(ins[f"aligned{h}"], p, skip=red)
        cop = count_copies(ins[f"copies{h}"], p, skip=red)
        wres = np.zeros(len(windows.chrom), dtype=bool)
        wali = np.zeros(len(windows.chrom))
        for c, sl in slices.items():
            wres[sl] = contained(res, c, windows.start[sl], windows.end[sl])
            wali[sl] = covered_fraction(ali, c, windows.start[sl], windows.end[sl])
        wkeys = [window_key(windows.chrom[i], int(windows.start[i]), int(windows.end[i])) for i in range(len(windows.chrom))]
        wcopies = np.array([cop["w"].get(k, 0) for k in wkeys])
        sat = np.array([k in cop["sat"]["w"] for k in wkeys], dtype=bool)
        unplaced = (wcopies == 0) & (wali >= p.min_present)
        wres &= ~sat & ~unplaced
        gres = []
        for g in genes:
            gs, ge = np.array([g[1]]), np.array([g[2]])
            ok = (g[2] - g[1] >= p.min_gene_len and bool(contained(res, g[0], gs, ge)[0])
                  and g[3] not in cop["sat"]["g"]
                  and not (cop["g"].get(g[3], 0) == 0 and covered_fraction(ali, g[0], gs, ge)[0] >= p.min_present))
            gres.append(ok)
        hap[h] = {"wsat": int(sat.sum()), "wunplaced": int((unplaced & ~sat).sum()), "wres": wres, "wcopies": wcopies, "gres": gres, "gcopies": [cop["g"].get(g[3], 0) for g in genes],
                  "resolved_bp": int(sum(int((e - s).sum()) for s, e in res.values())),
                  "redundant_contigs": len(red), "redundant_bp": int(sum(red.values()))}

    both = hap[1]["wres"] & hap[2]["wres"]
    cn = np.where(both, hap[1]["wcopies"] + hap[2]["wcopies"], -1)
    outs["dir"].mkdir(parents=True, exist_ok=True)
    _write_rows(outs["windows"], ["chrom", "start", "end", "hap1", "hap2", "cn"],
                ([windows.chrom[i], int(windows.start[i]), int(windows.end[i]),
                  _na(hap[1]["wcopies"][i], hap[1]["wres"][i]), _na(hap[2]["wcopies"][i], hap[2]["wres"][i]),
                  _na(cn[i], both[i])] for i in range(len(windows.chrom))))
    gene_rows, gcn = [], []
    for j, g in enumerate(genes):
        ok = hap[1]["gres"][j] and hap[2]["gres"][j]
        c = hap[1]["gcopies"][j] + hap[2]["gcopies"][j]
        gcn.append(c if ok else None)
        gene_rows.append([g[3], g[0], g[1], g[2], _na(hap[1]["gcopies"][j], hap[1]["gres"][j]),
                          _na(hap[2]["gcopies"][j], hap[2]["gres"][j]), _na(c, ok)])
    if genes:
        _write_rows(outs["genes"], ["gene_id", "chrom", "start", "end", "hap1", "hap2", "cn"], gene_rows)

    full = (windows.end - windows.start) == p.window_size
    spectrum = Counter(int(x) for x in cn[both & full])
    qc = {"fish": fish, "assembly": acc, "herring_version": __version__,
          "created": datetime.now(timezone.utc).isoformat(timespec="seconds"), "params": asdict(p),
          "windows": int(full.sum()),
          "windows_resolved_hap1": int((hap[1]["wres"] & full).sum()),
          "windows_resolved_hap2": int((hap[2]["wres"] & full).sum()),
          "windows_resolved_both": int((both & full).sum()),
          "windows_repeat_hap1": hap[1]["wsat"], "windows_repeat_hap2": hap[2]["wsat"],
          "windows_unplaced_hap1": hap[1]["wunplaced"], "windows_unplaced_hap2": hap[2]["wunplaced"],
          "resolved_bp_hap1": hap[1]["resolved_bp"], "resolved_bp_hap2": hap[2]["resolved_bp"],
          "redundant_contigs_hap1": hap[1]["redundant_contigs"], "redundant_contigs_hap2": hap[2]["redundant_contigs"],
          "redundant_bp_hap1": hap[1]["redundant_bp"], "redundant_bp_hap2": hap[2]["redundant_bp"],
          "window_cn_spectrum": {str(k): v for k, v in sorted(spectrum.items())},
          "window_frac_cn2": (spectrum.get(2, 0) / sum(spectrum.values())) if spectrum else None,
          "genes": len(genes), "genes_resolved_both": sum(1 for x in gcn if x is not None),
          "gene_cn_spectrum": {str(k): v for k, v in sorted(Counter(x for x in gcn if x is not None).items())}}
    tmp = outs["qc"].with_suffix(".part")
    tmp.write_text(json.dumps(qc, indent=1) + "\n")
    tmp.replace(outs["qc"])
    return qc


def run_truthset(results: Path, acc: str, ref_dir: Path, fish: list[str], *, force: bool = False,
                 p: TruthParams | None = None, log=print) -> list[dict]:
    from herring.copynumber import load_bed, load_windows

    p = p or TruthParams()
    truth_dir = Path(results) / "truthset"
    windows = load_windows(ref_dir, p.window_size)
    genes_bed = ref_dir / "features" / "genes.bed"
    genes = load_bed(genes_bed) if genes_bed.exists() else []
    out = []
    for f in fish:
        qc_path = fish_outputs(truth_dir, f, acc, p)["qc"]
        if qc_path.exists() and not force:
            log(f"{f}: done already (--force to redo)")
            out.append(json.loads(qc_path.read_text()))
            continue
        q = truth_for_fish(f, truth_dir, acc, windows, genes, p)
        n = q["windows_resolved_both"]
        log(f"{f}: {n:,} of {q['windows']:,} windows resolved in both haplotypes "
            f"({n / q['windows']:.0%}); {q['window_frac_cn2']:.1%} at copy number 2; "
            f"{q['genes_resolved_both']:,} genes")
        out.append(q)
    summary = truth_dir / f"truthset.{acc}.truth_qc.tsv"
    cols = ["fish", "windows", "windows_resolved_both", "window_frac_cn2", "genes_resolved_both",
            "resolved_bp_hap1", "resolved_bp_hap2", "redundant_bp_hap1", "redundant_bp_hap2"]
    _write_rows(summary, cols, ([q.get(c) for c in cols] for q in out), gz=False)
    return out


# ---------------------------------------------------------------- helpers

def _open(path: Path):
    path = Path(path)
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def _na(value, ok) -> str:
    return str(int(value)) if ok else "NA"


def _write_rows(path: Path, header: list[str], rows, gz: bool = True) -> None:
    tmp = path.with_name(path.name + ".part")
    with (gzip.open(tmp, "wt") if gz else open(tmp, "w")) as fh:  # noqa: SIM115
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join("NA" if v is None else str(v) for v in r) + "\n")
    tmp.replace(path)


__all__ = ["ReferenceError", "TruthParams", "TruthSetError", "fetch_truthset", "plan_truthset",
           "read_validation_sheet", "run_truthset", "write_validation_sheet"]
