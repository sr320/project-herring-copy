"""`herring` command line. The mirror command is vendored from project-white-whale
(VENDORED_FROM_WHITE_WHALE.md)."""
from __future__ import annotations

import sys
from pathlib import Path

import click

from herring import __version__
from herring.paths import find_repo


def _repo() -> Path:
    try:
        return find_repo()
    except FileNotFoundError as exc:
        raise click.ClickException(str(exc)) from None


def _table(rows: list[dict], columns: list[str]) -> str:
    if not rows:
        return "(none)"
    widths = {c: max(len(c), *(len(str(r.get(c, ""))) for r in rows)) for c in columns}
    lines = ["  ".join(c.ljust(widths[c]) for c in columns),
             "  ".join("-" * widths[c] for c in columns)]
    lines += ["  ".join(str(r.get(c, "")).ljust(widths[c]) for c in columns) for r in rows]
    return "\n".join(lines)


@click.group()
@click.version_option(__version__, prog_name="herring")
def main():
    """Herring copy number variation from public short-read data."""


@main.command("mirror-fastq")
@click.option("--accession", "accessions", multiple=True,
              help="BioProject to mirror (repeatable; default: every project in data/mirror_projects.yaml, in that order).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Mirror into this local directory instead of the data host's upload_target.")
@click.option("--staging", default=None, type=click.Path(file_okay=False),
              help="Where files are downloaded and checked before upload "
                   "(default: $HERRING_MIRROR_STAGING, else $HERRING_RAW/.mirror-staging).")
@click.option("--source", type=click.Choice(["ncbi", "ena"]), default="ncbi", show_default=True,
              help="ncbi: .sra from NCBI's S3 bucket converted with fasterq-dump, ENA as fallback per run; "
                   "ena: ENA's FASTQ only.")
@click.option("--jobs", default=4, show_default=True, help="Runs fetched at once.")
@click.option("--threads", default=4, show_default=True, help="fasterq-dump / pigz threads per run (ncbi).")
@click.option("--tmp", default=None, type=click.Path(file_okay=False),
              help="fasterq-dump scratch, ideally fast local disk (default: <staging>/tmp).")
@click.option("--limit-rate", "rate_mb", default=None, type=float, help="Total download rate cap, MB/s.")
@click.option("--max-gb", default=None, type=float,
              help="Stop starting new files once this much has been queued in this run.")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="Mirror runs with this ENA library_strategy (repeatable; default: those in "
                   "data/mirror_projects.yaml). Projects listed in metadata/samples.tsv use its include column.")
@click.option("--no-verify-remote", is_flag=True, help="Skip re-computing each MD5 on the data host.")
@click.option("--no-verify-fastq", is_flag=True,
              help="Skip decompressing ENA downloads to check whole records and ENA's read count.")
@click.option("--plan", "plan_only", is_flag=True, help="Show what is mirrored and what is left; download nothing.")
def mirror_fastq_cmd(accessions, dest, staging, source, jobs, threads, tmp, rate_mb, max_gb,
                     library_strategies, no_verify_remote, no_verify_fastq, plan_only):
    """Prefetch public herring FASTQ to the data host (gannet), verified and resumable.

    By default each run is taken from NCBI as .sra (MD5-checked), converted with
    fasterq-dump and checked against ENA's read and base counts; ENA's FASTQ
    (MD5-checked) is the fallback. Safe to rerun, e.g. nightly from cron on
    raven: files already mirrored are skipped, partial downloads resume, and a
    second copy started while one is running exits at once.
    """
    from herring.mirror import (
        LocalStore,
        MirrorError,
        SSHStore,
        configured_accessions,
        default_staging,
        load_data_host,
        mirror,
        plan_mirror,
    )

    repo = _repo()
    accs = list(accessions) or configured_accessions(repo)
    try:
        store = LocalStore(Path(dest)) if dest else SSHStore(load_data_host(repo)["upload_target"])
        if plan_only:
            plans = plan_mirror(repo, accs, store, library_strategies=list(library_strategies) or None)
        else:
            res = mirror(repo, accs, store, staging=Path(staging) if staging else default_staging(repo),
                         jobs=jobs, rate_mb=rate_mb, max_gb=max_gb, verify_remote=not no_verify_remote, verify_fastq=not no_verify_fastq,
                         source=source, threads=threads, tmp=Path(tmp) if tmp else None,
                         library_strategies=list(library_strategies) or None, log=click.echo)
            if res["locked"]:
                click.echo("Another mirror-fastq is running with this staging directory; nothing to do.")
                return
            plans = res["plans"]
    except MirrorError as exc:
        raise click.ClickException(str(exc)) from None

    just_done = set() if plan_only else set(res["mirrored"])
    rows = []
    for p in plans:
        todo = [f for f in p["todo"] if f"{p['accession']}/{f['file']}" not in just_done]
        if p.get("error"):
            rows.append({"accession": p["accession"], "files": "", "GB": "", "mirrored": "", "left GB": "",
                         "state": f"error: {p['error'][:60]}"})
            continue
        total = sum(int(f["bytes"] or 0) for f in p["files"]) / 1e9
        left = sum(int(f["bytes"] or 0) for f in todo) / 1e9
        done = len(p["files"]) - len(todo)
        rows.append({"accession": p["accession"], "files": len(p["files"]), "GB": f"{total:.1f}",
                     "mirrored": done, "left GB": f"{left:.1f}",
                     "state": "complete" if p["files"] and not todo else ("no files" if not p["files"] else "")})
    if plan_only:
        click.echo(f"Mirror at {store.label}\n")
    else:
        click.echo(f"\nMirrored {len(res['mirrored'])} file(s), {res['bytes'] / 1e9:.1f} GB this run "
                   f"({res['sources']['ncbi_sra']} converted from NCBI, {res['sources']['ena']} from ENA).\n")
    click.echo(_table(rows, ["accession", "files", "GB", "mirrored", "left GB", "state"]))
    for p in plans:
        for n in p.get("notes", []):
            click.echo(click.style(f"  {p['accession']}: {n}", fg="yellow"))
    if not plan_only and res["failed"]:
        click.echo(click.style(f"\n{len(res['failed'])} failed:", fg="red"))
        for what, why in res["failed"]:
            click.echo(click.style(f"  {what}: {why}", fg="red"))
        sys.exit(1)


@main.command("fetch-reference")
@click.option("--assembly", default=None,
              help="Assembly id or accession from data/reference/genome_assemblies.yaml (default: Ch_v3.1).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Bundle directory (default: $HERRING_REFERENCE/<ACCESSION>, else data/reference/<ACCESSION>).")
@click.option("--plan", "plan_only", is_flag=True, help="Show what would be fetched, with NCBI MD5s; download nothing.")
@click.option("--check", "check_only", is_flag=True, help="Verify an existing bundle against its provenance.")
def fetch_reference_cmd(assembly, dest, plan_only, check_only):
    """Fetch, MD5-verify and derive a reference bundle (genome, GTF, chrom.sizes, gene BEDs).

    The index, masks and window tracks are then built by workflows/reference.
    """
    from http.client import HTTPException

    from herring.reference import (
        ReferenceError,
        check_bundle,
        default_bundle_dir,
        fetch_bundle,
        plan_bundle,
        resolve_assembly,
    )

    repo = _repo()
    try:
        record = resolve_assembly(repo, assembly)
        target = Path(dest) if dest else default_bundle_dir(repo, record["ncbi_assembly_accession"])
        if check_only:
            problems = check_bundle(target)
            for p in problems:
                click.echo(click.style(f"problem: {p}", fg="red"))
            if problems:
                sys.exit(1)
            click.echo(f"ok: {target} matches its provenance")
            return
        if plan_only:
            plan = plan_bundle(repo, assembly)
            click.echo(f"{record['assembly_id']} ({record['ncbi_assembly_accession']}) -> {target}")
            for f in plan["files"]:
                click.echo(f"  {f['local']:12} {f['ncbi_md5']}  {f['url']}")
            return
        prov = fetch_bundle(repo, assembly, dest=target, log=click.echo)
    except ReferenceError as exc:
        raise click.ClickException(str(exc)) from None
    except (OSError, HTTPException) as exc:
        raise click.ClickException(f"could not read from NCBI (retried): {exc}") from None

    click.echo(f"\n{prov['assembly_id']}: {prov['sequences']:,} sequences, {prov['genome_length'] / 1e6:.1f} Mb")
    for name, n in prov["feature_counts"].items():
        click.echo(f"  {name:6} {n:>9,}")
    if prov["annotation_release_matches_registry"] is False:
        click.echo(click.style(
            f"\nThe GTF says {prov['gtf_header'].get('annotation-source')!r}, not the registered "
            f"{prov['registered_annotation_release']!r}. Update genome_assemblies.yaml before using this bundle.",
            fg="red"))
        sys.exit(1)
    click.echo(f"\nWrote {target}/reference_provenance.json")
    click.echo(f"Next: nextflow run workflows/reference -profile raven --genome_assembly {prov['ncbi_assembly_accession']}")


@main.command("samplesheet")
@click.option("--accession", required=True, help="BioProject (one of data/mirror_projects.yaml).")
@click.option("--out", default=None, type=click.Path(dir_okay=False),
              help="Default: samplesheets/<ACCESSION>.tsv.")
@click.option("--run", "runs", multiple=True, help="Only this run (repeatable).")
@click.option("--limit", default=None, type=int, help="At most this many samples (first by sample_id).")
@click.option("--ledger", default=None, type=click.Path(exists=True, dir_okay=False),
              help="Read this mirror_manifest.tsv instead of gannet's (data_host.yaml url_base).")
def samplesheet_cmd(accession, out, runs, limit, ledger):
    """Write the workflows/align sample sheet for the runs of a BioProject already on gannet."""
    import urllib.error

    from herring import samplesheet
    from herring.ena import ENAError
    from herring.mirror import LEDGER_NAME, MirrorError, load_data_host, read_ledger_text
    from herring.net import get_text

    repo = _repo()
    if ledger:
        text = Path(ledger).read_text()
    else:
        base = load_data_host(repo).get("url_base")
        if not base:
            raise click.ClickException("data/data_host.yaml has no url_base; pass --ledger.")
        try:
            text = get_text(f"{base.rstrip('/')}/raw/{accession}/{LEDGER_NAME}")
        except urllib.error.HTTPError as exc:
            if exc.code != 404:
                raise click.ClickException(f"could not read the gannet ledger: {exc}") from None
            text = ""
        except (urllib.error.URLError, OSError) as exc:
            raise click.ClickException(f"gannet unreachable: {exc}") from None
    try:
        rows, notes = samplesheet.build(repo, accession, read_ledger_text(text), runs=list(runs) or None,
                                        limit=limit)
    except (ENAError, MirrorError, urllib.error.URLError, OSError) as exc:
        raise click.ClickException(f"could not read ENA's run report: {exc}") from None
    for n in notes:
        click.echo(click.style(f"note: {n}", fg="yellow"), err=True)
    if not rows:
        raise click.ClickException(f"no run of {accession} is fully on gannet yet")
    path = samplesheet.write(rows, Path(out) if out else repo / "samplesheets" / f"{accession}.tsv")
    n_samples = len({r["sample_id"] for r in rows})
    click.echo(f"Wrote {path}: {len(rows)} run(s), {n_samples} sample(s)")


@main.command("copynumber")
@click.option("--bioproject", required=True, help="BioProject whose depth tracks to convert.")
@click.option("--assembly", default=None,
              help="Assembly id or accession the samples were aligned to (default: Ch_v3.1).")
@click.option("--results", default=None, type=click.Path(file_okay=False, exists=True),
              help="Align workflow outdir with depth/ (default: $HERRING_RESULTS).")
@click.option("--reference-dir", default=None, type=click.Path(file_okay=False, exists=True),
              help="Reference bundle (default: $HERRING_REFERENCE/<ACCESSION>).")
@click.option("--sample", "samples", multiple=True, help="Only this sample (repeatable).")
@click.option("--min-mappability", default=0.9, show_default=True, type=float)
@click.option("--force", is_flag=True, help="Redo samples that already have copy number.")
def copynumber_cmd(bioproject, assembly, results, reference_dir, samples, min_mappability, force):
    """GC-correct and BUSCO-normalise depth into copy number, per sample and per BioProject.

    Writes $HERRING_RESULTS/copynumber/<BIOPROJECT>/ (docs/copynumber.md).
    """
    from herring.copynumber import CopyNumberError, Params, default_results_dir, run_bioproject
    from herring.reference import ReferenceError, default_bundle_dir, resolve_assembly

    repo = _repo()
    try:
        acc = resolve_assembly(repo, assembly)["ncbi_assembly_accession"]
        ref = Path(reference_dir) if reference_dir else default_bundle_dir(repo, acc)
        res = run_bioproject(Path(results) if results else default_results_dir(), bioproject, acc, ref,
                             samples=list(samples) or None, force=force,
                             p=Params(min_mappability=min_mappability), log=click.echo)
    except (CopyNumberError, ReferenceError) as exc:
        raise click.ClickException(str(exc)) from None
    if res["skipped"]:
        click.echo(f"Already done (use --force to redo): {', '.join(res['skipped'])}")
    click.echo(f"Wrote {res['out_dir']}: {len(res['done'])} sample(s) now, "
               f"{len(res['done']) + len(res['skipped'])} in the cohort files")


# ---------------------------------------------------------------- phase 2 validation (docs/validation.md)

@main.command("fetch-truthset")
@click.option("--fish", "fish", multiple=True, help="Only this fish (repeatable; default: all in data/truthset.yaml).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Default: $HERRING_REFERENCE/truthset, else data/reference/truthset.")
@click.option("--plan", "plan_only", is_flag=True, help="List the assemblies with NCBI MD5s; download nothing.")
def fetch_truthset_cmd(fish, dest, plan_only):
    """Download the truth set's haplotype assemblies from NCBI (MD5-checked)."""
    from http.client import HTTPException

    from herring.reference import ReferenceError
    from herring.truthset import TruthSetError, fetch_truthset, plan_truthset

    repo = _repo()
    try:
        if plan_only:
            rows = plan_truthset(repo, list(fish) or None)
            click.echo(_table(rows, ["fish", "haplotype", "accession", "illumina", "ncbi_md5"]))
            return
        manifest = fetch_truthset(repo, list(fish) or None, dest=Path(dest) if dest else None, log=click.echo)
    except (TruthSetError, ReferenceError) as exc:
        raise click.ClickException(str(exc)) from None
    except (OSError, HTTPException) as exc:
        raise click.ClickException(f"could not read from NCBI (retried): {exc}") from None
    click.echo(f"\nWrote {manifest}")
    click.echo("Next: herring validation-sheet --samplesheet samplesheets/PRJNA1023520.tsv")


@main.command("validation-sheet")
@click.option("--samplesheet", "samplesheets", multiple=True, required=True,
              type=click.Path(exists=True, dir_okay=False),
              help="Align sample sheet(s) holding the truth-set fish (repeatable).")
@click.option("--out", default="samplesheets/validation.tsv", show_default=True, type=click.Path(dir_okay=False))
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Where fetch-truthset wrote truthset.tsv (default: $HERRING_REFERENCE/truthset).")
def validation_sheet_cmd(samplesheets, out, dest):
    """Pair each truth-set fish with its Illumina sample_id and haplotype files."""
    from herring.truthset import TruthSetError, write_validation_sheet

    try:
        rows = write_validation_sheet(_repo(), [Path(x) for x in samplesheets], Path(out),
                                      dest=Path(dest) if dest else None)
    except TruthSetError as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(_table(rows, ["fish", "illumina", "sample_id"]))
    click.echo(f"\nWrote {out}")


@main.command("truthset-cn")
@click.option("--validation-sheet", "sheet", default="samplesheets/validation.tsv", show_default=True,
              type=click.Path(exists=True, dir_okay=False))
@click.option("--assembly", default=None, help="Reference the haplotypes were aligned to (default: Ch_v3.1).")
@click.option("--results", default=None, type=click.Path(file_okay=False, exists=True),
              help="Outdir holding truthset/ (default: $HERRING_RESULTS).")
@click.option("--reference-dir", default=None, type=click.Path(file_okay=False, exists=True),
              help="Reference bundle (default: $HERRING_REFERENCE/<ACCESSION>).")
@click.option("--fish", "fish", multiple=True, help="Only this fish (repeatable).")
@click.option("--force", is_flag=True, help="Redo fish already done.")
def truthset_cn_cmd(sheet, assembly, results, reference_dir, fish, force):
    """Diploid truth copy number per window and gene, from workflows/truthset's outputs."""
    from herring.copynumber import CopyNumberError, default_results_dir
    from herring.reference import ReferenceError, default_bundle_dir, resolve_assembly
    from herring.truthset import TruthSetError, read_validation_sheet, run_truthset

    repo = _repo()
    try:
        acc = resolve_assembly(repo, assembly)["ncbi_assembly_accession"]
        ref = Path(reference_dir) if reference_dir else default_bundle_dir(repo, acc)
        names = [r["fish"] for r in read_validation_sheet(Path(sheet)) if not fish or r["fish"] in fish]
        run_truthset(Path(results) if results else default_results_dir(), acc, ref, names,
                     force=force, log=click.echo)
    except (TruthSetError, CopyNumberError, ReferenceError) as exc:
        raise click.ClickException(str(exc)) from None


@main.command("validate")
@click.option("--validation-sheet", "sheet", default="samplesheets/validation.tsv", show_default=True,
              type=click.Path(exists=True, dir_okay=False))
@click.option("--assembly", default=None, help="Default: Ch_v3.1.")
@click.option("--results", default=None, type=click.Path(file_okay=False, exists=True),
              help="Default: $HERRING_RESULTS.")
@click.option("--bioproject", default="PRJNA1023520", show_default=True, help="The truth set's Illumina BioProject.")
@click.option("--depths", default="15,5,2", show_default=True, help="Downsampled depths to score.")
def validate_cmd(sheet, assembly, results, bioproject, depths):
    """Score copy number and SV calls at each depth against the truth set; set thresholds."""
    from herring.copynumber import CopyNumberError, default_results_dir
    from herring.reference import ReferenceError, resolve_assembly
    from herring.truthset import TruthSetError, read_validation_sheet
    from herring.validate import ValidateError, run_validate

    repo = _repo()
    try:
        acc = resolve_assembly(repo, assembly)["ncbi_assembly_accession"]
        fish = {r["fish"]: r["sample_id"] for r in read_validation_sheet(Path(sheet))
                if r["illumina"] == "true" and r["sample_id"]}
        doc = run_validate(Path(results) if results else default_results_dir(), acc, fish, bioproject,
                           [int(d) for d in depths.split(",") if d], log=click.echo)
    except (TruthSetError, ValidateError, CopyNumberError, ReferenceError) as exc:
        raise click.ClickException(str(exc)) from None
    rows = [t for t in doc["thresholds"] if t["tier"] != "calls" or t["caller"] == "merged"]
    click.echo(_table(rows, ["tier", "depth", "mapq", "caller", "class", "min_size"]))


@main.command("build-dashboard")
@click.option("--out", default=None, type=click.Path(dir_okay=False), help="Default: site/data.json.")
@click.option("--no-ena", is_flag=True, help="Do not ask ENA for each project's FASTQ sizes.")
@click.option("--no-mirror", is_flag=True, help="Do not read the gannet mirror ledgers.")
@click.option("--no-results", is_flag=True, help="Do not read alignment, copy number and validation results on gannet.")
@click.option("--remote", default="origin", show_default=True)
def build_dashboard_cmd(out, no_ena, no_mirror, no_results, remote):
    """Write site/data.json for the GitHub Pages dashboard (site/index.html)."""
    import urllib.error

    from herring.dashboard import build, read_results, read_validation, write
    from herring.ena import ENAError
    from herring.mirror import (
        LEDGER_NAME,
        MirrorError,
        configured_accessions,
        load_data_host,
        read_ledger_text,
        wanted_files,
    )
    from herring.net import get_text

    repo = _repo()
    accs = configured_accessions(repo)
    wanted: dict = {}
    for acc in accs:
        if no_ena:
            wanted[acc] = None
            continue
        try:
            wanted[acc] = wanted_files(repo, acc)[0]
        except (ENAError, MirrorError, urllib.error.URLError, OSError) as exc:
            click.echo(click.style(f"ENA unreadable for {acc}: {exc}", fg="yellow"), err=True)
            wanted[acc] = None

    base = load_data_host(repo).get("url_base")
    ledgers = None
    if base and not no_mirror:
        ledgers = {}
        for acc in accs:
            try:
                ledgers[acc] = read_ledger_text(get_text(f"{base.rstrip('/')}/raw/{acc}/{LEDGER_NAME}"))
            except urllib.error.HTTPError as exc:
                if exc.code != 404:
                    click.echo(click.style(f"mirror ledger unreadable for {acc}: {exc}", fg="yellow"), err=True)
                    ledgers = None
                    break
                ledgers[acc] = {}          # nothing mirrored yet
            except (urllib.error.URLError, OSError) as exc:
                click.echo(click.style(f"gannet unreachable: {exc}", fg="yellow"), err=True)
                ledgers = None
                break

    results = None
    if base and not no_results:
        results = read_results(base, accs, get_text)
        if results is None:
            click.echo(click.style("gannet results unreadable", fg="yellow"), err=True)

    validation = None
    if base and not no_results:
        validation = read_validation(base, get_text)
        if validation is None:
            click.echo(click.style("gannet validation results unreadable", fg="yellow"), err=True)

    data = build(repo, wanted=wanted, ledgers=ledgers, repo_url=_repo_url(repo, remote), url_base=base,
                 results=results, validation=validation)
    path = write(data, Path(out) if out else repo / "site" / "data.json")
    t = data["totals"]
    click.echo(f"Wrote {path}: {t['projects']} projects, {t['runs']} runs, {t['gb_planned']} GB planned, "
               f"{t['mirrored_gb']} GB on gannet ({t['projects_complete']} complete)"
               + (f", {data['results']['with_copy_number']} samples with copy number" if data["results"] else ""))


def _repo_url(repo: Path, remote: str) -> str:
    """The GitHub URL of the repository: from Actions' environment, else the remote."""
    import os
    import re
    import subprocess

    if os.environ.get("GITHUB_REPOSITORY"):
        return f"{os.environ.get('GITHUB_SERVER_URL', 'https://github.com')}/{os.environ['GITHUB_REPOSITORY']}"
    origin = subprocess.run(["git", "remote", "get-url", remote], cwd=repo, capture_output=True,
                            text=True).stdout.strip()
    m = re.search(r"github\.com[:/](.+?)(\.git)?$", origin)
    return f"https://github.com/{m.group(1)}" if m else ""
