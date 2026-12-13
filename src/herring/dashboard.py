"""Build site/data.json, the data behind the GitHub Pages dashboard (site/index.html).

Modelled on project-white-whale's dashboard. Nothing on the page is typed in;
it is assembled from:

* data/mirror_projects.yaml                the BioProjects in scope, in mirror order
* data/phases.yaml                         where each phase of PLAN.md stands
* data/findings.yaml                       key findings so far, written by hand
* metadata/ena-runs-*.tsv                  the committed ENA inventory: species, country
                                           and collection date of every run
* ENA's read-run report (live)             FASTQ files and bytes each project will need
* raw/<ACCESSION>/mirror_manifest.tsv      what is mirrored on gannet (data_host.yaml url_base)
* depth/<BIOPROJECT>/, copynumber/<BIOPROJECT>/<BP>.<ACC>.cn_qc.tsv
                                           samples aligned, and copy number QC per cohort, on gannet
* validation/depth_tier.tsv, calls.tsv     phase 2 scores against the assembled fish, on gannet

The Pages workflow (.github/workflows/pages.yml) runs `herring build-dashboard`
on every push to main and every few hours, so mirror progress shows up without
a commit.
"""
from __future__ import annotations

import csv
import json
import re
import statistics
import subprocess
import urllib.error
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

from herring.mirror import ena_md5, excluded_runs, load_mirror_config
from herring.reference import load_assemblies

INVENTORY_GLOB = "ena-runs-*.tsv"
SPECIES = {"Clupea harengus": "Atlantic", "Clupea pallasii": "Pacific"}
EARLIEST_YEAR = 1970   # dates before this are counted, not plotted (one run says 1905)


def load_phases(repo: Path) -> list[dict]:
    path = Path(repo) / "data" / "phases.yaml"
    return (yaml.safe_load(path.read_text()) or {}).get("phases", []) if path.exists() else []


def load_findings(repo: Path, repo_url: str = "") -> list[dict]:
    """Key findings from data/findings.yaml, newest first; a repository path in
    `source` becomes a link to that file on GitHub."""
    path = Path(repo) / "data" / "findings.yaml"
    items = (yaml.safe_load(path.read_text()) or {}).get("findings", []) if path.exists() else []
    out = []
    for f in items:
        src = str(f.get("source") or "")
        if src and not src.startswith(("http://", "https://")) and repo_url:
            src = f"{repo_url.rstrip('/')}/blob/main/{src}"
        out.append({"title": f["title"], "text": f.get("text", ""), "phase": str(f.get("phase", "")),
                    "date": str(f.get("date", "")), "source": src or None})
    return sorted(out, key=lambda f: f["date"], reverse=True)


def load_inventory(repo: Path) -> list[dict]:
    """Every run in the newest committed inventory of each species (files sort by date)."""
    newest: dict[str, Path] = {}
    for p in sorted((Path(repo) / "metadata").glob(INVENTORY_GLOB)):
        newest[p.name.rsplit("-", 3)[0]] = p
    rows = []
    for p in newest.values():
        with p.open(newline="") as fh:
            rows += list(csv.DictReader(fh, delimiter="\t"))
    return rows


def _in_scope(row: dict, cfg: dict) -> bool:
    return (row.get("library_strategy") in cfg["library_strategies"]
            and row.get("instrument_platform") in cfg["platforms"]
            and row.get("library_source") in cfg["library_sources"]
            and row.get("scientific_name") in SPECIES)


def _year(date: str) -> int | None:
    try:
        return int((date or "")[:4])
    except ValueError:
        return None


def project_inventory(rows: list[dict], cfg: dict) -> dict[str, dict]:
    """Per BioProject: runs per species, countries, collection years, bases (in-scope runs only)."""
    accs = {p["accession"] for p in cfg["projects"]}
    out: dict[str, dict] = {}
    for r in rows:
        acc = r.get("study_accession")
        if acc not in accs or not _in_scope(r, cfg):
            continue
        p = out.setdefault(acc, {"species": Counter(), "countries": Counter(), "years": Counter(),
                                 "undated": 0, "bases": 0, "run_ids": set()})
        p["run_ids"].add(r.get("run_accession"))
        p["species"][SPECIES[r["scientific_name"]]] += 1
        country = (r.get("country") or "").split(":")[0].strip()
        if country:
            p["countries"][country] += 1
        y = _year(r.get("collection_date"))
        if y is None:
            p["undated"] += 1
        else:
            p["years"][y] += 1
        p["bases"] += int(r.get("base_count") or 0)
    return out


def sampling_through_time(rows: list[dict], cfg: dict) -> dict:
    """Runs per collection year and species, over every in-scope project."""
    accs = {p["accession"] for p in cfg["projects"]}
    counts = {sp: Counter() for sp in SPECIES.values()}
    early = Counter()
    undated = Counter()
    for r in rows:
        if r.get("study_accession") not in accs or not _in_scope(r, cfg):
            continue
        sp, y = SPECIES[r["scientific_name"]], _year(r.get("collection_date"))
        if y is None:
            undated[sp] += 1
        elif y < EARLIEST_YEAR:
            early[sp] += 1
        else:
            counts[sp][y] += 1
    years = sorted({y for c in counts.values() for y in c})
    span = list(range(years[0], years[-1] + 1)) if years else []
    return {"years": span,
            "series": [{"species": sp, "counts": [counts[sp].get(y, 0) for y in span],
                        "early": early[sp], "undated": undated[sp]} for sp in SPECIES.values()]}


def mirror_summary(files: list[dict] | None, ledger: dict[str, dict] | None) -> dict | None:
    """What of a project's wanted files is on gannet against ENA's current MD5. None if unknown."""
    if ledger is None:
        return None
    if files is None:
        rows = list(ledger.values())
    else:
        rows = [ledger[f["file"]] for f in files
                if f["file"] in ledger and ena_md5(ledger[f["file"]]) == f["md5"]]
    sources = Counter(r.get("source") or "" for r in rows)
    return {"files": len(rows),
            "gb": round(sum(int(r.get("bytes") or 0) for r in rows) / 1e9, 1),
            "runs": len({r.get("run_accession") for r in rows}),
            "from_ncbi": sources.get("ncbi_sra", 0),
            "from_ena": len(rows) - sources.get("ncbi_sra", 0),
            "last_mirrored": max((r.get("mirrored_on") or "" for r in rows), default="")}


RESULTS_TIER = "q20"
_HREF = re.compile(r'href="([^"?/][^"]*)"')
_QC_NAME = re.compile(r"^(?P<bp>[^.]+)\.(?P<acc>GC[AF]_\d+\.\d+)\.cn_qc\.tsv$")


def listing(html: str) -> list[str]:
    """Entries of an Apache directory index (sub-directories keep their trailing slash)."""
    return _HREF.findall(html)


def _num(v: str | None) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _median(xs: list[float | None]) -> float | None:
    xs = [x for x in xs if x is not None]
    return round(statistics.median(xs), 4) if xs else None


def cohort_qc(text: str, tier: str = RESULTS_TIER) -> list[dict]:
    """One row per sample of a <BP>.<ACC>.cn_qc.tsv, for one MAPQ tier."""
    out = []
    for r in csv.DictReader(text.splitlines(), delimiter="\t"):
        if r.get("tier") != tier:
            continue
        out.append({"sample": r["sample"],
                    "depth": _num(r.get("median_depth_pass")),
                    "genome_cn": _num(r.get("genome_median_cn")),
                    "busco_frac": _num(r.get("busco_frac_cn_1.5_2.5")),
                    "busco_mad": _num(r.get("busco_cn_mad"))})
    return out


def read_results(url_base: str, bioprojects: list[str], get) -> dict | None:
    """What is aligned and has copy number on gannet, per BioProject. None if gannet is unreadable.

    `get(url) -> str` reads one URL and raises urllib errors (herring.net.get_text).
    """
    base = url_base.rstrip("/")

    def ls(path: str) -> list[str]:
        try:
            return listing(get(f"{base}/{path}"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return []
            raise

    out: dict = {"aligned": {}, "cohorts": []}
    try:
        for bp in bioprojects:
            out["aligned"][bp] = sum(e.endswith("/") for e in ls(f"depth/{bp}/"))
            entries = ls(f"copynumber/{bp}/")
            for name in entries:
                m = _QC_NAME.match(name)
                if not m or m["bp"] != bp:
                    continue
                url = f"{base}/copynumber/{bp}/"
                stem = name[: -len(".cn_qc.tsv")]
                out["cohorts"].append({
                    "bioproject": bp, "assembly_accession": m["acc"],
                    "samples": cohort_qc(get(url + name)),
                    "qc_url": url + name,
                    "matrix_urls": {t: url + f"{stem}.genes.{t}.cn.tsv.gz" for t in ("q0", "q20")
                                    if f"{stem}.genes.{t}.cn.tsv.gz" in entries},
                })
    except (urllib.error.URLError, OSError):
        return None
    return out


def results_summary(results: dict | None, projects: list[dict], assemblies: list[dict]) -> dict | None:
    """Per cohort (BioProject x assembly): sample count, medians of the copy number QC, files."""
    if results is None:
        return None
    names = {a["ncbi_assembly_accession"]: a["assembly_id"] for a in assemblies}
    default = next((a["ncbi_assembly_accession"] for a in assemblies if a.get("default")), None)
    species = {p["accession"]: p["species"] for p in projects}
    order = {p["accession"]: i for i, p in enumerate(projects)}
    cohorts = []
    for c in sorted(results["cohorts"], key=lambda c: (order.get(c["bioproject"], 99),
                                                      c["assembly_accession"] != default)):
        s = c["samples"]
        sp = species.get(c["bioproject"]) or {}
        cohorts.append({
            "bioproject": c["bioproject"],
            "assembly_accession": c["assembly_accession"],
            "assembly": names.get(c["assembly_accession"], c["assembly_accession"]),
            "default_assembly": c["assembly_accession"] == default,
            "species": max(sp, key=sp.get) if sp else None,
            "aligned": results["aligned"].get(c["bioproject"]),
            "n": len(s),
            "median_depth": _median([x["depth"] for x in s]),
            "median_genome_cn": _median([x["genome_cn"] for x in s]),
            "median_busco_frac": _median([x["busco_frac"] for x in s]),
            "min_busco_frac": min((x["busco_frac"] for x in s if x["busco_frac"] is not None), default=None),
            "qc_url": c["qc_url"], "matrix_urls": c["matrix_urls"],
            "samples": s,
        })
    on_default = {x["sample"] for c in cohorts if c["default_assembly"] for x in c["samples"]}
    return {"tier": RESULTS_TIER, "default_assembly": names.get(default, default),
            "cohorts": cohorts,
            "aligned": sum(results["aligned"].values()),
            "with_copy_number": len(on_default),
            "bioprojects": len({c["bioproject"] for c in cohorts})}


VALIDATION_DEPTHS = ("full", "15x", "5x", "2x")
VALIDATION_CALLERS = (("manta", "Manta"), ("delly", "delly"), ("merged", "merged (2+ callers)"))


def _tsv(text: str) -> list[dict]:
    return list(csv.DictReader(text.splitlines(), delimiter="\t"))


def validation_summary(depth_tier: str, calls: str) -> dict:
    """Phase 2 headline numbers from herring validate's depth_tier.tsv and calls.tsv (MAPQ 0 tier).

    depth: per depth and block size, the mean over fish (not the pseudo-pool) of
    sensitivity (all, gains, losses), false positive rate and precision, and the
    truth-altered blocks summed over fish. calls: deletion recall and precision
    per caller and depth, over all sizes and for 1-10 kb.
    """
    depth = []
    rows = [r for r in _tsv(depth_tier) if r.get("tier") == "q0" and not r["fish"].startswith("POOL")]
    for d in VALIDATION_DEPTHS:
        for kb in ("1", "10"):
            rs = [r for r in rows if r["depth"] == d and r["block_kb"] == kb]
            if not rs:
                continue
            depth.append({"depth": d, "block_kb": int(kb), "fish": len(rs),
                          "truth_altered": sum(int(_num(r["truth_altered"]) or 0) for r in rs),
                          **{k: _mean_of(rs, k) for k in ("sensitivity", "sensitivity_gain", "sensitivity_loss",
                                                          "fpr", "precision")}})
    crows = {(r["depth"], r["caller"], r["class"], r["size_bin"]): r for r in _tsv(calls)}
    out_calls = []
    for caller, label in VALIDATION_CALLERS:
        for d in VALIDATION_DEPTHS:
            for size in ("all", "1-10kb"):
                r = crows.get((d, caller, "DEL", size))
                if r:
                    out_calls.append({"caller": caller, "label": label, "depth": d, "size_bin": size,
                                      "recall": _num(r["recall"]), "precision": _num(r["precision"]),
                                      "truth_events": int((_num(r["tp_base"]) or 0) + (_num(r["fn"]) or 0))})
    return {"depth": depth, "calls": out_calls}


def _mean_of(rows: list[dict], key: str) -> float | None:
    xs = [v for v in (_num(r.get(key)) for r in rows) if v is not None]
    return round(statistics.fmean(xs), 4) if xs else None


def read_validation(url_base: str, get) -> dict | None:
    """validation_summary() of the files on gannet; None if they are missing or unreadable."""
    base = url_base.rstrip("/") + "/validation/"
    try:
        return validation_summary(get(base + "depth_tier.tsv"), get(base + "calls.tsv")) | {
            "url": base, "thresholds_url": base + "thresholds.tsv"}
    except (urllib.error.URLError, OSError, KeyError):
        return None


def _git(repo: Path, *args: str) -> str:
    proc = subprocess.run(["git", *args], cwd=repo, capture_output=True, text=True)
    return proc.stdout.strip() if proc.returncode == 0 else ""


def build(repo: Path, *, wanted: dict[str, list[dict] | None], ledgers: dict[str, dict] | None,
          repo_url: str, url_base: str | None, results: dict | None = None,
          validation: dict | None = None, now: datetime | None = None) -> dict:
    """The dashboard's data.

    `wanted`: per accession, the files the mirror wants (from ENA), or None if ENA
    could not be read. `ledgers`: per accession, the gannet ledger ({} when there is
    none yet); None for the whole dict when gannet could not be read.
    `results`: from read_results(), or None when gannet's results could not be read.
    """
    repo = Path(repo)
    cfg = load_mirror_config(repo)
    rows = load_inventory(repo)
    inv = project_inventory(rows, cfg)
    excluded = excluded_runs(repo)
    projects = []
    for p in cfg["projects"]:
        acc = p["accession"]
        files = wanted.get(acc)
        i = inv.get(acc) or {"species": Counter(), "countries": Counter(), "years": Counter(),
                             "undated": 0, "bases": 0, "run_ids": set()}
        m = mirror_summary(files, (ledgers or {}).get(acc)) if ledgers is not None else None
        planned_gb = round(sum(int(f["bytes"] or 0) for f in files) / 1e9, 1) if files is not None else None
        years = sorted(i["years"])
        if files is not None and m is not None and files and m["files"] >= len(files):
            state = "complete"
        elif m and m["files"]:
            state = "mirroring"
        else:
            state = "waiting"
        projects.append({
            "accession": acc, "note": p.get("note", ""),
            "species": dict(i["species"]),
            "runs": sum(i["species"].values()),
            "gbases": round(i["bases"] / 1e9),
            "countries": [c for c, _ in i["countries"].most_common()],
            "years": [years[0], years[-1]] if years else None,
            "undated": i["undated"],
            "excluded_runs": len(i["run_ids"] & set(excluded)),
            "files_planned": len(files) if files is not None else None,
            "gb_planned": planned_gb,
            "mirror": m, "state": state,
            "url": f"https://www.ebi.ac.uk/ena/browser/view/{acc}",
            "mirror_url": f"{url_base.rstrip('/')}/raw/{acc}/" if url_base else None,
        })

    phases = load_phases(repo)
    known = [x for x in projects if x["gb_planned"] is not None]
    totals = {
        "projects": len(projects),
        "runs": sum(x["runs"] for x in projects),
        "runs_by_species": dict(sum((Counter(x["species"]) for x in projects), Counter())),
        "gb_planned": round(sum(x["gb_planned"] for x in known), 1),
        "planned_complete": len(known) == len(projects),
        "files_planned": sum(x["files_planned"] or 0 for x in projects),
        "mirrored_gb": round(sum((x["mirror"] or {}).get("gb", 0) for x in projects), 1),
        "mirrored_files": sum((x["mirror"] or {}).get("files", 0) for x in projects),
        "excluded_runs": sum(x["excluded_runs"] for x in projects),
        "projects_complete": sum(x["state"] == "complete" for x in projects),
        "countries": len({c for x in projects for c in x["countries"]}),
        "phases_done": sum(ph.get("status") == "done" for ph in phases),
    }
    summary = results_summary(results, projects, load_assemblies(repo)) if results is not None else None
    return {
        "generated_at": (now or datetime.now(timezone.utc)).isoformat(timespec="seconds"),
        "commit": _git(repo, "rev-parse", "--short", "HEAD"),
        "repo_url": repo_url,
        "ena_available": all(wanted.get(p["accession"]) is not None for p in cfg["projects"]),
        "mirror_available": ledgers is not None,
        "phases": phases,
        "findings": load_findings(repo, repo_url),
        "projects": projects,
        "time": sampling_through_time(rows, cfg),
        "results_available": summary is not None,
        "results": summary,
        "validation": validation,
        "totals": totals,
    }


def write(data: dict, out: Path) -> Path:
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=1) + "\n")
    return out
