"""Write the sample sheet workflows/align reads: one row per mirrored run.

Runs come from ENA's read-run report (which also says which runs belong to
one biological sample), filtered as the mirror filters them, and are kept only
when every FASTQ file of the run is in the BioProject's gannet ledger with
ENA's current MD5. The ledger's own MD5 of the gannet copy goes in the sheet,
and the workflow checks each file against it before trimming, so a truncated
transfer from gannet cannot reach the aligner.

Runs of one sample share a sample_id; the workflow aligns them separately (one
read group each) and merges them before duplicate marking.
"""
from __future__ import annotations

import csv
import re
from collections.abc import Callable
from pathlib import Path

from herring.ena import fetch_run_report
from herring.mirror import ena_md5, wanted_files

COLUMNS = ["sample_id", "sample_accession", "bioproject", "run_accession", "layout",
           "fastq_1", "fastq_2", "md5_1", "md5_2", "read_count"]
_UNSAFE = re.compile(r"[^A-Za-z0-9._-]+")


def _sample_ids(report: list[dict]) -> dict[str, str]:
    """sample_accession -> sample_id: the submitter's alias made path-safe, or the accession
    when the alias is empty or two samples would share it."""
    alias = {}
    for r in report:
        acc = r.get("sample_accession") or r["run_accession"]
        alias.setdefault(acc, _UNSAFE.sub("_", (r.get("sample_alias") or "").strip()).strip("._-"))
    counts: dict[str, int] = {}
    for a in alias.values():
        counts[a] = counts.get(a, 0) + 1
    return {acc: (a if a and counts[a] == 1 else acc) for acc, a in alias.items()}


def build(repo: Path, accession: str, ledger: dict[str, dict], *,
          runs: list[str] | None = None, limit: int | None = None,
          fetch_runs: Callable[[str], list[dict]] | None = None) -> tuple[list[dict], list[str]]:
    """Sample sheet rows for one BioProject, and notes on runs left out."""
    report = (fetch_runs or fetch_run_report)(accession)
    files, notes = wanted_files(repo, accession, fetch_runs=lambda _acc: report)
    by_run: dict[str, list[dict]] = {}
    for f in files:
        by_run.setdefault(f["run_accession"], []).append(f)
    sample_of = {r["run_accession"]: r.get("sample_accession") or r["run_accession"] for r in report}
    ids = _sample_ids(report)

    if runs:
        missing = sorted(set(runs) - set(by_run))
        if missing:
            notes.append(f"asked for but not wanted by the mirror: {missing[:5]}")
        by_run = {k: v for k, v in by_run.items() if k in set(runs)}

    rows, not_mirrored, odd = [], [], []
    for run in sorted(by_run):
        fs = sorted(by_run[run], key=lambda f: int(f["mate"]))
        done = [ledger.get(f["file"]) for f in fs]
        if not all(d and ena_md5(d) == f["md5"] for d, f in zip(done, fs, strict=True)):
            not_mirrored.append(run)
            continue
        if len(fs) not in (1, 2):
            odd.append(run)
            continue
        sample = sample_of.get(run, run)
        rows.append({
            "sample_id": ids.get(sample, sample), "sample_accession": sample, "bioproject": accession,
            "run_accession": run, "layout": "PAIRED" if len(fs) == 2 else "SINGLE",
            "fastq_1": fs[0]["file"], "fastq_2": fs[1]["file"] if len(fs) == 2 else "",
            "md5_1": done[0]["md5"], "md5_2": done[1]["md5"] if len(fs) == 2 else "",
            "read_count": fs[0].get("read_count", ""),
        })
    if not_mirrored:
        notes.append(f"{len(not_mirrored)} run(s) not (fully) on gannet yet: {not_mirrored[:5]}")
    if odd:
        notes.append(f"{len(odd)} run(s) with more than two FASTQ files left out: {odd[:5]}")

    if limit is not None:
        keep = sorted({r["sample_id"] for r in rows})[:limit]
        rows = [r for r in rows if r["sample_id"] in set(keep)]
    rows.sort(key=lambda r: (r["sample_id"], r["run_accession"]))
    return rows, notes


def write(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path
