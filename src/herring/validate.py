"""Score copy number and SV calls against the truth set (PLAN.md 3.5, phase 2).

``herring validate`` reads, under ``$HERRING_RESULTS``:

* truth: ``truthset/<fish>/<fish>.<ACC>.{w<W>,genes}.truth_cn.tsv.gz`` (herring truthset-cn)
* depth tier: ``copynumber/<set>/<sample>/<sample>.<ACC>.{w<W>.q<T>.cn.bed.gz,genes.q<T>.cn.tsv.gz}``
  for the full-depth BioProject and each downsampled pseudo-BioProject
* calls: ``validation/truvari/<set>/<fish>/<caller>.<class>/`` (workflows/benchmark)

and writes ``validation/``:

* ``depth_tier.tsv``  per fish (and ``POOL``, the mean of all fish), set, MAPQ
  tier and block size: windows where truth and depth copy number disagree.
* ``genes.tsv``       the same per gene (gene family tier).
* ``calls.tsv``       recall, precision and F1 per set, caller, class and size
  bin, summed over fish.
* ``thresholds.tsv``  the smallest block size (depth tier) and SV size bin
  (callers) that meet the targets, per depth: PLAN.md 3.5's fixed thresholds.
  A block size or bin counts only if it holds at least ``min_truth``
  truth-altered blocks (summed over fish for the individual tier) or truth
  events; ``n_truth`` gives the count behind each pass.
* ``validation.json`` all of the above with the parameters.

**Depth tier.** Consecutive windows are grouped into blocks of 1, 10 and 100
(1, 10 and 100 kb at 1 kb windows) within a chromosome; a block is scored only
if every window passes the copy number mask and is resolved in both
haplotypes. Block truth and estimate are mean copy numbers. A block is
*altered* when its value differs from 2 by at least ``cn_delta`` (0.5 = one
haplotype copy). Sensitivity: altered truth blocks whose estimate is altered in
the same direction. False positive rate: truth-2 blocks whose estimate is
altered. Correlation and mean absolute error over all scored blocks.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from herring import __version__

SIZE_BINS = [(50, 1_000, "50bp-1kb"), (1_000, 10_000, "1-10kb"), (10_000, 100_000, "10-100kb"),
             (100_000, 10**12, ">=100kb")]


class ValidateError(RuntimeError):
    pass


@dataclass(frozen=True)
class ValidateParams:
    window_size: int = 1000
    blocks: tuple = (1, 10, 100)
    cn_delta: float = 0.5
    min_sensitivity: float = 0.8
    max_fpr: float = 0.05
    min_recall: float = 0.8
    min_precision: float = 0.8
    min_truth: int = 20          # truth-altered blocks (depth) or truth events (calls) a pass needs
    tiers: tuple = (0, 20)
    callers: tuple = field(default=("cnvpytor1k", "cnvpytor10k", "delly", "manta", "merged"))


def depth_label(set_name: str, bioproject: str) -> str:
    if set_name == bioproject:
        return "full"
    m = re.fullmatch(re.escape(bioproject) + r"-ds(\d+)x", set_name)
    if not m:
        raise ValidateError(f"{set_name} is neither {bioproject} nor {bioproject}-ds<D>x")
    return f"{m.group(1)}x"


# ---------------------------------------------------------------- readers

def read_truth_windows(path: Path) -> tuple[list[str], np.ndarray, np.ndarray]:
    chrom, start, cn = [], [], []
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom.append(f[0])
            start.append(int(f[1]))
            cn.append(np.nan if f[5] == "NA" else float(f[5]))
    return chrom, np.array(start), np.array(cn)


def read_cn_windows(path: Path, chrom: list[str], start: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """copynumber window table, row by row against the truth windows: (cn, pass)."""
    cn = np.full(len(chrom), np.nan)
    ok = np.zeros(len(chrom), dtype=bool)
    i = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if i >= len(chrom) or f[0] != chrom[i] or int(f[1]) != start[i]:
                raise ValidateError(f"{path}: row {i + 1} ({f[0]}:{f[1]}) does not match the truth windows")
            cn[i] = np.nan if f[3] in ("NA", "nan", "") else float(f[3])
            ok[i] = f[4] == "1"
            i += 1
    if i != len(chrom):
        raise ValidateError(f"{path}: {i} rows, the truth has {len(chrom)}")
    return cn, ok


def read_gene_table(path: Path, col: str) -> dict[str, float]:
    out = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            v = r.get(col)
            out[r["gene_id"]] = float("nan") if v in (None, "", "NA", "nan") else float(v)
    return out


# ---------------------------------------------------------------- depth tier

def blocks(chrom: list[str], usable: np.ndarray, k: int) -> np.ndarray:
    """(n, k) index array: consecutive runs of k windows within a chromosome, every window usable."""
    starts = []
    i, n = 0, len(chrom)
    while i < n:
        j = i
        while j < n and chrom[j] == chrom[i]:
            j += 1
        starts.append(np.arange(i, j - k + 1, k))
        i = j
    s = np.concatenate(starts) if starts else np.zeros(0, dtype=int)
    idx = s[:, None] + np.arange(k)[None, :]
    return idx[usable[idx].all(axis=1)] if len(idx) else idx.reshape(0, k)


def score_blocks(truth: np.ndarray, est: np.ndarray, delta: float) -> dict:
    n = len(truth)
    if not n:
        return {"blocks": 0}
    t_alt = np.abs(truth - 2) >= delta
    e_alt = np.abs(est - 2) >= delta
    same_dir = np.sign(truth - 2) == np.sign(est - 2)
    t_gain, t_loss = t_alt & (truth > 2), t_alt & (truth < 2)
    ref = np.abs(truth - 2) < 1e-9
    out = {"blocks": int(n), "truth_altered": int(t_alt.sum()), "truth_gain": int(t_gain.sum()),
           "truth_loss": int(t_loss.sum()), "truth_cn2": int(ref.sum()),
           "sensitivity": _ratio((t_alt & e_alt & same_dir).sum(), t_alt.sum()),
           "sensitivity_gain": _ratio((t_gain & e_alt & same_dir).sum(), t_gain.sum()),
           "sensitivity_loss": _ratio((t_loss & e_alt & same_dir).sum(), t_loss.sum()),
           "fpr": _ratio((ref & e_alt).sum(), ref.sum()),
           "precision": _ratio((t_alt & e_alt & same_dir).sum(), e_alt.sum()),
           "mae": float(np.mean(np.abs(truth - est))),
           "r": float(np.corrcoef(truth, est)[0, 1]) if n > 2 and truth.std() > 0 and est.std() > 0 else None}
    return out


def depth_tier(results: Path, acc: str, fish_samples: dict[str, str], sets: list[str], bioproject: str,
               p: ValidateParams) -> tuple[list[dict], list[dict]]:
    """Window and gene rows for every fish, the pool, set and MAPQ tier."""
    truth_dir = results / "truthset"
    win_rows, gene_rows = [], []
    truths = {}
    for fish in fish_samples:
        path = truth_dir / fish / f"{fish}.{acc}.w{p.window_size}.truth_cn.tsv.gz"
        if not path.exists():
            raise ValidateError(f"{path} missing: run herring truthset-cn")
        truths[fish] = read_truth_windows(path)
    chrom, start = next(iter(truths.values()))[:2]
    for set_name in sets:
        label = depth_label(set_name, bioproject)
        for t in p.tiers:
            ests, oks = {}, {}
            for fish, sample in fish_samples.items():
                cpath = results / "copynumber" / set_name / sample / f"{sample}.{acc}.w{p.window_size}.q{t}.cn.bed.gz"
                if not cpath.exists():
                    continue
                ests[fish], oks[fish] = read_cn_windows(cpath, chrom, start)
            for fish in ests:
                tcn = truths[fish][2]
                usable = oks[fish] & ~np.isnan(tcn) & ~np.isnan(ests[fish])
                for k in p.blocks:
                    idx = blocks(chrom, usable, k)
                    tb, eb = tcn[idx].mean(axis=1), ests[fish][idx].mean(axis=1)
                    win_rows.append({"fish": fish, "set": set_name, "depth": label, "tier": f"q{t}",
                                     "block_kb": k * p.window_size // 1000, **score_blocks(tb, eb, p.cn_delta)})
            if len(ests) >= 2:      # pseudo-pool: mean of fish, as the ~2x populations are analysed
                fishes = sorted(ests)
                tstack = np.vstack([truths[f][2] for f in fishes])
                estack = np.vstack([ests[f] for f in fishes])
                usable = np.all(np.vstack([oks[f] for f in fishes]), axis=0) \
                    & ~np.isnan(tstack).any(axis=0) & ~np.isnan(estack).any(axis=0)
                tm, em = tstack.mean(axis=0), estack.mean(axis=0)
                for k in p.blocks:
                    idx = blocks(chrom, usable, k)
                    tb, eb = tm[idx].mean(axis=1), em[idx].mean(axis=1)
                    win_rows.append({"fish": f"POOL{len(fishes)}", "set": set_name, "depth": label, "tier": f"q{t}",
                                     "block_kb": k * p.window_size // 1000, **score_blocks(tb, eb, p.cn_delta)})
            for fish, sample in fish_samples.items():
                gpath = results / "copynumber" / set_name / sample / f"{sample}.{acc}.genes.q{t}.cn.tsv.gz"
                tpath = truth_dir / fish / f"{fish}.{acc}.genes.truth_cn.tsv.gz"
                if not (gpath.exists() and tpath.exists()):
                    continue
                tg, eg = read_gene_table(tpath, "cn"), read_gene_table(gpath, "cn")
                ids = [g for g in tg if not math.isnan(tg[g]) and not math.isnan(eg.get(g, float("nan")))]
                gene_rows.append({"fish": fish, "set": set_name, "depth": label, "tier": f"q{t}",
                                  **score_blocks(np.array([tg[g] for g in ids]), np.array([eg[g] for g in ids]), p.cn_delta)})
    return win_rows, gene_rows


# ---------------------------------------------------------------- calls

def vcf_sizes(path: Path) -> list[int]:
    if not path.exists():
        return []
    out = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            m = re.search(r"(?:^|;)SVLEN=(-?\d+)", line.split("\t")[7])
            if m:
                out.append(abs(int(m.group(1))))
    return out


def bin_counts(sizes: list[int]) -> dict[str, int]:
    out = {name: 0 for _, _, name in SIZE_BINS}
    for s in sizes:
        for lo, hi, name in SIZE_BINS:
            if lo <= s < hi:
                out[name] += 1
                break
    return out


def calls_tier(results: Path, sets: list[str], bioproject: str, p: ValidateParams) -> list[dict]:
    """Recall/precision per set x caller x class x size bin, summed over fish."""
    root = results / "validation" / "truvari"
    agg: dict[tuple, dict[str, int]] = defaultdict(lambda: {"tp_base": 0, "fn": 0, "tp_comp": 0, "fp": 0, "fish": 0})
    for set_name in sets:
        sdir = root / set_name
        if not sdir.exists():
            continue
        for fdir in sorted(x for x in sdir.iterdir() if x.is_dir()):
            for cdir in sorted(x for x in fdir.iterdir() if x.is_dir()):
                caller, _, cls = cdir.name.rpartition(".")
                counts = {k: bin_counts(vcf_sizes(cdir / f"{k.replace('_', '-')}.vcf.gz"))
                          for k in ("tp_base", "fn", "tp_comp", "fp")}
                for _, _, b in SIZE_BINS + [(0, 0, "all")]:
                    a = agg[(set_name, caller, cls, b)]
                    a["fish"] += 1
                    for k in counts:
                        a[k] += sum(counts[k].values()) if b == "all" else counts[k][b]
    rows = []
    for (set_name, caller, cls, b), a in sorted(agg.items()):
        rec = _ratio(a["tp_base"], a["tp_base"] + a["fn"])
        prec = _ratio(a["tp_comp"], a["tp_comp"] + a["fp"])
        f1 = (2 * rec * prec / (rec + prec)) if rec and prec else None
        rows.append({"set": set_name, "depth": depth_label(set_name, bioproject), "caller": caller, "class": cls,
                     "size_bin": b, **a, "recall": rec, "precision": prec, "f1": f1})
    return rows


# ---------------------------------------------------------------- thresholds

def _first_pass(d: dict, p: ValidateParams) -> tuple[str, int | None]:
    """Smallest block size whose (sensitivity, FPR, n_truth) meets the targets."""
    thin = False
    for kb, (s, f, n) in sorted(d.items()):
        if s is None or f is None or s < p.min_sensitivity or f > p.max_fpr:
            continue
        if n < p.min_truth:
            thin = True
            continue
        return f"{kb} kb", n
    return ("too few truth blocks" if thin else "none tested"), None


def thresholds(win_rows: list[dict], call_rows: list[dict], p: ValidateParams) -> list[dict]:
    out = []
    pooled = defaultdict(list)
    for r in win_rows:
        if not r["fish"].startswith("POOL") and r.get("blocks"):
            pooled[(r["depth"], r["tier"], r["block_kb"])].append(r)
    by_depth = defaultdict(dict)
    for (depth, tier, kb), rs in pooled.items():
        sens = _mean([x["sensitivity"] for x in rs])
        fpr = _mean([x["fpr"] for x in rs])
        by_depth[(depth, tier)][kb] = (sens, fpr, sum(x["truth_altered"] for x in rs))
    crit = f"sensitivity >= {p.min_sensitivity}, FPR <= {p.max_fpr}, >= {p.min_truth} truth-altered blocks"
    for (depth, tier), d in sorted(by_depth.items()):
        size, n = _first_pass(d, p)
        out.append({"tier": "depth (individual)", "depth": depth, "mapq": tier, "caller": "copynumber",
                    "class": "any", "min_size": size, "n_truth": n,
                    "criterion": f"mean {crit} (summed over fish)"})
    pools = defaultdict(dict)
    for r in win_rows:
        if r["fish"].startswith("POOL") and r.get("blocks"):
            pools[(r["depth"], r["tier"])][r["block_kb"]] = (r.get("sensitivity"), r.get("fpr"), r["truth_altered"])
    for (depth, tier), d in sorted(pools.items()):
        size, n = _first_pass(d, p)
        out.append({"tier": "depth (pseudo-pool)", "depth": depth, "mapq": tier, "caller": "copynumber",
                    "class": "any", "min_size": size, "n_truth": n, "criterion": crit})
    grid = defaultdict(dict)
    for r in call_rows:
        if r["size_bin"] != "all":
            grid[(r["depth"], r["caller"], r["class"])][r["size_bin"]] = (
                r["recall"], r["precision"], r["tp_base"] + r["fn"])
    order = [name for _, _, name in SIZE_BINS]
    for (depth, caller, cls), d in sorted(grid.items()):
        # a bin with fewer than min_truth truth events is no evidence either way
        ev = {k: v for k, v in d.items() if v[0] is not None and v[2] >= p.min_truth}
        thin = any(v[0] is not None and v[2] < p.min_truth for v in d.values())
        first, n = None, None
        for i, name in enumerate(order):
            if name not in ev:
                continue
            rest = [ev[x] for x in order[i:] if x in ev]
            if all(rc >= p.min_recall and (pr is None or pr >= p.min_precision) for rc, pr, _ in rest):
                first, n = name, ev[name][2]
                break
        out.append({"tier": "calls", "depth": depth, "mapq": "", "caller": caller, "class": cls,
                    "min_size": first or ("too few truth events" if thin and not ev else "none tested"),
                    "n_truth": n,
                    "criterion": (f"recall >= {p.min_recall} and precision >= {p.min_precision} in this and every "
                                  f"larger bin with >= {p.min_truth} truth events")})
    return out


# ---------------------------------------------------------------- driver

def run_validate(results: Path, acc: str, fish_samples: dict[str, str], bioproject: str, depths: list[int],
                 p: ValidateParams | None = None, log=print) -> dict:
    p = p or ValidateParams()
    results = Path(results)
    sets = [bioproject] + [f"{bioproject}-ds{d}x" for d in depths]
    win_rows, gene_rows = depth_tier(results, acc, fish_samples, sets, bioproject, p)
    call_rows = calls_tier(results, sets, bioproject, p)
    thr = thresholds(win_rows, call_rows, p)
    out = results / "validation"
    out.mkdir(parents=True, exist_ok=True)
    _tsv(out / "depth_tier.tsv", win_rows)
    _tsv(out / "genes.tsv", gene_rows)
    _tsv(out / "calls.tsv", call_rows)
    _tsv(out / "thresholds.tsv", thr)
    doc = {"herring_version": __version__, "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "assembly": acc, "bioproject": bioproject, "sets": sets, "fish": fish_samples,
           "params": asdict(p), "size_bins": [b[2] for b in SIZE_BINS],
           "depth_tier": win_rows, "genes": gene_rows, "calls": call_rows, "thresholds": thr}
    (out / "validation.json").write_text(json.dumps(doc, indent=1, default=_json) + "\n")
    log(f"Wrote {out}/: depth_tier.tsv ({len(win_rows)} rows), genes.tsv ({len(gene_rows)}), "
        f"calls.tsv ({len(call_rows)}), thresholds.tsv ({len(thr)}), validation.json")
    return doc


# ---------------------------------------------------------------- helpers

def _ratio(a, b):
    return float(a) / float(b) if b else None


def _mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


def _json(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    raise TypeError(type(o))


def _tsv(path: Path, rows: list[dict]) -> None:
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    with path.open("w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
        wr.writerow(cols)
        for r in rows:
            wr.writerow(["NA" if r.get(c) is None else (f"{r[c]:.4g}" if isinstance(r.get(c), float) else r[c])
                         for c in cols])
