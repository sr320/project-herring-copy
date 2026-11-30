"""Depth to copy number, per sample and per BioProject (PLAN.md 3.4).

Inputs are the align workflow's mosdepth tracks and the reference bundle:

- ``depth/<BP>/<sample>/<sample>.<ACC>.w<W>.q<T>.regions.bed.gz`` (1 kb windows)
- ``depth/<BP>/<sample>/<sample>.<ACC>.genes.q<T>.regions.bed.gz`` (annotated bundles)
- ``<bundle>/windows/windows_<W>.tsv.gz``: GC fraction, N fraction, mappability
- ``<bundle>/masks/busco_single_copy.bed``: the copy number 2 baseline

For each MAPQ tier (0 and 20), separately:

1. **Mask.** A window passes if it is full length, on a chromosome-scale
   sequence, has no more than ``max_n_frac`` Ns and mean mappability of at least
   ``min_mappability``. Only passing windows are used to fit anything below; every
   window still gets a copy number, flagged with ``pass``.
2. **GC correction**, in two passes. First by the window's own GC (1 % bins):
   each bin's factor is its median depth over the median of all passing windows.
   Then, on that corrected depth, the same by regional GC, the mean over the
   ``regional_windows`` (101 kb) centred on the window, in 0.5 % bins. The second
   pass matters: on the truth-set fish, copy number after the first pass still
   fell from about 2.1 to 1.1 across regional GC 0.39-0.49. Bins with too few
   windows take the nearest supported bin's factor.
3. **Normalisation.** The baseline is the median, over BUSCO complete single-copy
   genes, of each gene's mean GC-corrected depth (passing windows whose midpoint
   lies in the gene). Copy number = 2 x corrected depth / baseline.
4. **Genes.** mosdepth's per-gene mean depth, GC-corrected with the gene's GC
   (overlap-weighted from the windows), on the same baseline. Genes are not
   masked: for collapsed multicopy families the total depth is the answer
   (PLAN.md 3.4, gene family tier).

QC per tier goes to ``<sample>.<ACC>.cn_qc.json``: the genome-wide median copy
number of passing windows (about 2 if the baseline is sound), its spread, the
spread of BUSCO genes (the negative control in PLAN.md 3.5), per-chromosome
medians, and the GC curve.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import os
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from herring import __version__

TIERS = (0, 20)


class CopyNumberError(RuntimeError):
    pass


@dataclass(frozen=True)
class Params:
    window_size: int = 1000
    min_mappability: float = 0.9
    max_n_frac: float = 0.01
    min_chrom_len: int = 5_000_000
    gc_bin: float = 0.01
    regional_windows: int = 101
    regional_gc_bin: float = 0.005
    min_bin_windows: int = 200


# ---------------------------------------------------------------- reference

@dataclass
class Windows:
    chrom: list[str]
    start: np.ndarray
    end: np.ndarray
    gc: np.ndarray
    n_frac: np.ndarray
    mappability: np.ndarray
    chrom_len: dict[str, int]

    def mask(self, p: Params) -> np.ndarray:
        big = np.array([self.chrom_len[c] >= p.min_chrom_len for c in self.chrom])
        return ((self.end - self.start) == p.window_size) & big \
            & ~np.isnan(self.gc) & (self.n_frac <= p.max_n_frac) \
            & (np.nan_to_num(self.mappability, nan=0.0) >= p.min_mappability)

    def regional_gc(self, k: int) -> np.ndarray:
        """Mean GC over the k windows centred on each window (within a chromosome)."""
        out = np.full(len(self.chrom), np.nan)
        for sl in self.chrom_slices().values():
            g = self.gc[sl]
            kern = np.ones(min(k, len(g)))          # 'same' needs the kernel no longer than the signal
            ok = ~np.isnan(g)
            num = np.convolve(np.where(ok, g, 0.0), kern, mode="same")
            den = np.convolve(ok.astype(float), kern, mode="same")
            with np.errstate(invalid="ignore", divide="ignore"):
                out[sl] = num / den
        return out

    def chrom_slices(self) -> dict[str, slice]:
        out, i = {}, 0
        n = len(self.chrom)
        while i < n:
            c, j = self.chrom[i], i
            while j < n and self.chrom[j] == c:
                j += 1
            out[c] = slice(i, j)
            i = j
        return out


def _float(s: str) -> float:
    return float("nan") if s in ("NA", ".", "") else float(s)


def load_windows(bundle: Path, window_size: int) -> Windows:
    path = bundle / "windows" / f"windows_{window_size}.tsv.gz"
    if not path.exists():
        raise CopyNumberError(f"{path} missing: run workflows/reference for this bundle")
    chrom, start, end, gc, nf, mp = [], [], [], [], [], []
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom.append(f[0])
            start.append(int(f[1]))
            end.append(int(f[2]))
            gc.append(_float(f[3]))
            nf.append(_float(f[4]))
            mp.append(_float(f[5]))
    sizes = {}
    for line in (bundle / "chrom.sizes").read_text().splitlines():
        c, n = line.split("\t")[:2]
        sizes[c] = int(n)
    return Windows(chrom, np.array(start), np.array(end), np.array(gc), np.array(nf),
                   np.array(mp), sizes)


def load_bed(path: Path) -> list[tuple[str, int, int, str]]:
    rows = []
    for line in path.read_text().splitlines():
        if line and not line.startswith("#"):
            f = line.split("\t")
            rows.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""))
    return rows


# ---------------------------------------------------------------- per sample

def read_window_depth(path: Path, w: Windows) -> np.ndarray:
    """mosdepth --by <W> means, checked row by row against the reference windows."""
    depth = np.empty(len(w.chrom))
    i = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, s, e, d = line.rstrip("\n").split("\t")[:4]
            if i >= len(depth) or c != w.chrom[i] or int(s) != w.start[i] or int(e) != w.end[i]:
                raise CopyNumberError(f"{path}: row {i + 1} ({c}:{s}-{e}) does not match the reference windows")
            depth[i] = float(d)
            i += 1
    if i != len(depth):
        raise CopyNumberError(f"{path}: {i} rows, the reference has {len(depth)} windows")
    return depth


def read_gene_depth(path: Path) -> list[tuple[str, int, int, str, float]]:
    out = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out.append((f[0], int(f[1]), int(f[2]), f[3], float(f[-1])))
    return out


def gc_curve(gc: np.ndarray, depth: np.ndarray, fit: np.ndarray, p: Params,
             width: float | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    """Per-bin factor (bin median / overall median) and the number of windows per bin."""
    width = width or p.gc_bin
    nbins = int(round(1 / width))
    d, g = depth[fit], gc[fit]
    overall = float(np.median(d)) if len(d) else 0.0
    if overall <= 0:
        raise CopyNumberError("median depth of passing windows is 0")
    idx = np.clip((g / width).astype(int), 0, nbins - 1)
    factor = np.full(nbins, np.nan)
    counts = np.bincount(idx, minlength=nbins)
    order = np.argsort(idx, kind="stable")
    bounds = np.searchsorted(idx[order], np.arange(nbins + 1))
    for b in range(nbins):
        if counts[b] >= p.min_bin_windows:
            m = float(np.median(d[order[bounds[b]:bounds[b + 1]]]))
            if m > 0:
                factor[b] = m / overall
    ok = np.flatnonzero(~np.isnan(factor))
    if not len(ok):
        raise CopyNumberError("no GC bin has enough passing windows")
    for b in np.flatnonzero(np.isnan(factor)):          # nearest supported bin
        factor[b] = factor[ok[np.argmin(np.abs(ok - b))]]
    return factor, counts, overall


def gc_factor(factor: np.ndarray, gc: np.ndarray, p: Params, width: float | None = None) -> np.ndarray:
    idx = np.clip((np.nan_to_num(gc, nan=0.5) / (width or p.gc_bin)).astype(int), 0, len(factor) - 1)
    f = factor[idx]
    f[np.isnan(gc)] = np.nan
    return f


def busco_baseline(w: Windows, corrected: np.ndarray, passing: np.ndarray, busco: list,
                   slices: dict[str, slice]) -> tuple[float, np.ndarray]:
    """Median over BUSCO genes of each gene's mean corrected depth; also each gene's value."""
    per_gene = []
    for c, s, e, _ in busco:
        sl = slices.get(c)
        if sl is None:
            continue
        mid = (w.start[sl] + w.end[sl]) / 2
        sel = (mid >= s) & (mid < e) & passing[sl]
        if sel.any():
            per_gene.append(float(np.mean(corrected[sl][sel])))
    if not per_gene:
        raise CopyNumberError("no BUSCO gene has a passing window")
    vals = np.array(per_gene)
    base = float(np.median(vals))
    if base <= 0:
        raise CopyNumberError("BUSCO baseline depth is 0")
    return base, vals


def region_gc(w: Windows, slices: dict[str, slice], c: str, s: int, e: int) -> float:
    sl = slices.get(c)
    if sl is None:
        return float("nan")
    st, en, g = w.start[sl], w.end[sl], w.gc[sl]
    lo = np.searchsorted(en, s, side="right")
    hi = np.searchsorted(st, e, side="left")
    if hi <= lo:
        return float("nan")
    ov = np.minimum(en[lo:hi], e) - np.maximum(st[lo:hi], s)
    gg = g[lo:hi]
    ok = ~np.isnan(gg) & (ov > 0)
    return float(np.sum(gg[ok] * ov[ok]) / np.sum(ov[ok])) if ok.any() else float("nan")


def _at(w: Windows, slices, values: np.ndarray, c: str, s: int, e: int) -> float:
    """Value of a per-window track at the window holding a region's midpoint."""
    sl = slices.get(c)
    if sl is None:
        return float("nan")
    i = min(int(np.searchsorted(w.end[sl], (s + e) // 2, side="right")), sl.stop - sl.start - 1)
    return float(values[sl][i])


def _mad(x: np.ndarray) -> float:
    x = x[~np.isnan(x)]
    return float(np.median(np.abs(x - np.median(x)))) if len(x) else float("nan")


def _r(x: float, n: int = 4) -> float | None:
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else round(x, n)


def sample_tier(w: Windows, slices, passing, busco, depth, genes, p: Params, regional: np.ndarray) -> dict:
    factor, counts, overall = gc_curve(w.gc, depth, passing, p)
    f = gc_factor(factor, w.gc, p)
    first = depth / f
    rw = p.regional_gc_bin
    rfit = passing & ~np.isnan(regional)
    rfactor, rcounts, _ = gc_curve(regional, first, rfit, p, rw)
    rf = gc_factor(rfactor, regional, p, rw)
    corrected = first / rf
    base, busco_vals = busco_baseline(w, corrected, passing, busco, slices)
    cn = 2 * corrected / base
    busco_cn = 2 * busco_vals / base
    per_chrom = {c: _r(float(np.nanmedian(cn[sl][passing[sl]])), 3)
                 for c, sl in slices.items() if passing[sl].any()}
    gene_rows = []
    for c, s, e, gid, d in genes or []:
        g = region_gc(w, slices, c, s, e)
        gf = gc_factor(factor, np.array([g]), p)[0] * gc_factor(rfactor, np.array([_at(w, slices, regional, c, s, e)]), p, rw)[0]
        gcn = 2 * d / gf / base if not math.isnan(gf) else float("nan")
        gene_rows.append((gid, c, s, e, d, g, gcn))
    pcn = cn[passing]
    qc = {
        "windows": len(cn), "windows_pass": int(passing.sum()),
        "median_depth_pass": _r(overall, 3),
        "busco_genes": len(busco_vals), "busco_baseline_depth": _r(base, 3),
        "genome_median_cn": _r(float(np.median(pcn)), 3),
        "genome_cn_mad": _r(_mad(pcn), 3),
        "busco_cn_mad": _r(_mad(busco_cn), 3),
        "busco_frac_cn_1.5_2.5": _r(float(np.mean((busco_cn >= 1.5) & (busco_cn <= 2.5))), 4),
        "chrom_median_cn": per_chrom,
        "gc_curve": [{"gc": round(b * p.gc_bin, 3), "windows": int(counts[b]), "factor": _r(float(factor[b]))}
                     for b in range(len(factor)) if counts[b]],
        "regional_gc_curve": [{"gc": round(b * rw, 3), "windows": int(rcounts[b]), "factor": _r(float(rfactor[b]))}
                              for b in range(len(rfactor)) if rcounts[b]],
    }
    return {"cn": cn, "genes": gene_rows, "qc": qc}


def _fmt(x: float, n: int = 3) -> str:
    return "NA" if math.isnan(x) else f"{x:.{n}f}"


def write_windows(path: Path, w: Windows, cn: np.ndarray, passing: np.ndarray) -> None:
    tmp = path.with_suffix(".part")
    with gzip.open(tmp, "wt", compresslevel=6) as fh:
        fh.write("#chrom\tstart\tend\tcn\tpass\n")
        for i in range(len(cn)):
            fh.write(f"{w.chrom[i]}\t{w.start[i]}\t{w.end[i]}\t{_fmt(cn[i])}\t{int(passing[i])}\n")
    tmp.replace(path)


def write_genes(path: Path, rows: list[tuple]) -> None:
    tmp = path.with_suffix(".part")
    with gzip.open(tmp, "wt") as fh:
        fh.write("gene_id\tchrom\tstart\tend\tdepth\tgc\tcn\n")
        for gid, c, s, e, d, g, cn in rows:
            fh.write(f"{gid}\t{c}\t{s}\t{e}\t{d:.2f}\t{_fmt(g)}\t{_fmt(cn)}\n")
    tmp.replace(path)


def sample_outputs(out_dir: Path, sample: str, acc: str, p: Params) -> dict:
    d = out_dir / sample
    return {"dir": d, "qc": d / f"{sample}.{acc}.cn_qc.json",
            **{f"windows_q{t}": d / f"{sample}.{acc}.w{p.window_size}.q{t}.cn.bed.gz" for t in TIERS},
            **{f"genes_q{t}": d / f"{sample}.{acc}.genes.q{t}.cn.tsv.gz" for t in TIERS}}


def run_sample(sample: str, depth_dir: Path, out_dir: Path, acc: str, w: Windows, busco: list,
               p: Params, ref_dir: Path) -> dict:
    slices = w.chrom_slices()
    passing = w.mask(p)
    regional = w.regional_gc(p.regional_windows)
    outs = sample_outputs(out_dir, sample, acc, p)
    outs["dir"].mkdir(parents=True, exist_ok=True)
    qc = {"sample": sample, "assembly": acc, "herring_version": __version__,
          "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
          "params": asdict(p), "reference_dir": str(ref_dir), "depth_dir": str(depth_dir / sample),
          "tiers": {}}
    for t in TIERS:
        wpath = depth_dir / sample / f"{sample}.{acc}.w{p.window_size}.q{t}.regions.bed.gz"
        gpath = depth_dir / sample / f"{sample}.{acc}.genes.q{t}.regions.bed.gz"
        if not wpath.exists():
            raise CopyNumberError(f"{wpath} missing")
        genes = read_gene_depth(gpath) if gpath.exists() else None
        res = sample_tier(w, slices, passing, busco, read_window_depth(wpath, w), genes, p, regional)
        write_windows(outs[f"windows_q{t}"], w, res["cn"], passing)
        if genes is not None:
            write_genes(outs[f"genes_q{t}"], res["genes"])
        qc["tiers"][f"q{t}"] = res["qc"]
    tmp = outs["qc"].with_suffix(".part")
    tmp.write_text(json.dumps(qc, indent=1) + "\n")
    tmp.replace(outs["qc"])
    return qc


# ---------------------------------------------------------------- per BioProject

QC_COLUMNS = ["sample", "tier", "median_depth_pass", "busco_baseline_depth", "genome_median_cn",
              "genome_cn_mad", "busco_genes", "busco_cn_mad", "busco_frac_cn_1.5_2.5", "windows_pass"]


def write_cohort(out_dir: Path, bioproject: str, acc: str, samples: list[str], p: Params) -> list[Path]:
    """QC table and gene x sample copy number matrices for one BioProject."""
    written = []
    qcs = [json.loads(sample_outputs(out_dir, s, acc, p)["qc"].read_text()) for s in samples]
    qc_path = out_dir / f"{bioproject}.{acc}.cn_qc.tsv"
    with qc_path.open("w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
        wr.writerow(QC_COLUMNS)
        for q in qcs:
            for tier, m in q["tiers"].items():
                wr.writerow([q["sample"], tier] + ["NA" if m.get(c) is None else m[c] for c in QC_COLUMNS[2:]])
    written.append(qc_path)
    for t in TIERS:
        paths = [sample_outputs(out_dir, s, acc, p)[f"genes_q{t}"] for s in samples]
        if not all(x.exists() for x in paths):
            continue
        cols, ids = [], None
        for x in paths:
            with gzip.open(x, "rt") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            these = [r["gene_id"] for r in rows]
            if ids is None:
                ids = these
            elif these != ids:
                raise CopyNumberError(f"{x}: gene list differs from the first sample's")
            cols.append([r["cn"] for r in rows])
        mpath = out_dir / f"{bioproject}.{acc}.genes.q{t}.cn.tsv.gz"
        with gzip.open(mpath, "wt") as fh:
            fh.write("gene_id\t" + "\t".join(samples) + "\n")
            for i, gid in enumerate(ids):
                fh.write(gid + "\t" + "\t".join(c[i] for c in cols) + "\n")
        written.append(mpath)
    return written


def default_results_dir() -> Path:
    base = os.environ.get("HERRING_RESULTS")
    if not base:
        raise CopyNumberError("set HERRING_RESULTS or pass --results")
    return Path(base)


def run_bioproject(results: Path, bioproject: str, acc: str, ref_dir: Path, *, samples: list[str] | None = None,
                   force: bool = False, p: Params | None = None, log=print) -> dict:
    p = p or Params()
    depth_dir = results / "depth" / bioproject
    out_dir = results / "copynumber" / bioproject
    if not depth_dir.is_dir():
        raise CopyNumberError(f"{depth_dir} not found")
    found = sorted(d.name for d in depth_dir.iterdir()
                   if (d / f"{d.name}.{acc}.w{p.window_size}.q0.regions.bed.gz").exists())
    if samples:
        missing = sorted(set(samples) - set(found))
        if missing:
            raise CopyNumberError(f"no {acc} depth for: {', '.join(missing)}")
        found = [s for s in found if s in samples]
    if not found:
        raise CopyNumberError(f"no samples with {acc} depth under {depth_dir}")
    w = load_windows(ref_dir, p.window_size)
    busco_path = ref_dir / "masks" / "busco_single_copy.bed"
    if not busco_path.exists() or not busco_path.stat().st_size:
        raise CopyNumberError(f"{busco_path} missing or empty: run workflows/reference with BUSCO")
    busco = load_bed(busco_path)
    done, skipped = [], []
    for s in found:
        if not force and sample_outputs(out_dir, s, acc, p)["qc"].exists():
            skipped.append(s)
            continue
        q = run_sample(s, depth_dir, out_dir, acc, w, busco, p, ref_dir)
        t = q["tiers"]["q20"]
        log(f"{s}: baseline {t['busco_baseline_depth']}x, genome median CN {t['genome_median_cn']}, "
            f"BUSCO in 1.5-2.5: {t['busco_frac_cn_1.5_2.5']:.1%} (q20)")
        done.append(s)
    all_samples = sorted(set(done) | set(skipped))
    written = write_cohort(out_dir, bioproject, acc, all_samples, p)
    return {"done": done, "skipped": skipped, "written": [str(x) for x in written], "out_dir": str(out_dir)}
