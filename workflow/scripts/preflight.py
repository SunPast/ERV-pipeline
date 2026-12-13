#!/usr/bin/env python3
"""Fail-fast checks before a run starts.

Everything here is a problem that is cheap to detect up front and expensive to
discover hours into a run:

  * a reference file that does not exist (the DAG dies after the queue starts);
  * a BAM that is truncated (missing BGZF EOF) or is a STAR *.tmp.* shard --
    tools either stop at the truncation point or read 1/30 of the data;
  * a sample sheet with duplicate names or rows without BAM/FASTQ;
  * a temp root that does not exist or is not writable (jobs die mid-write);
  * a container bind that would hide the BAMs (samtools: "No such file").

Exit code 0 only when every check passes. Warnings do not fail the run.

Usage:
    python3 workflow/scripts/preflight.py [--config config/config.yaml]
                                          [--samples config/samples.tsv]
"""
import argparse
import os
import shutil
import sys

BGZF_EOF = bytes.fromhex(
    "1f8b08040000000000ff0600424302001b0003000000000000000000"
)
REQUIRED_REFS = ["genome_fa", "gene_gtf", "rmsk_table", "te_gtf_official"]


def load_yaml(path):
    try:
        import yaml
    except ImportError:
        sys.exit("PyYAML is required for preflight (pip install pyyaml)")
    with open(path) as fh:
        return yaml.safe_load(fh)


def reference_paths(cfg):
    """Mirror the derivation in workflow/rules/common.smk."""
    P = dict(cfg.get("paths") or {})
    refdir = P.get("refdir") or cfg.get("refdir")
    derived = {
        "genome_fa": "genome.fa",
        "gene_gtf": "gencode.v34.annotation.gtf",
        "rmsk_table": "rmsk.txt",
        "te_gtf_official": "TEtranscripts_hg38_rmsk_TE.gtf.gz",
    }
    if refdir:
        for key, name in derived.items():
            P.setdefault(key, os.path.join(refdir, name))
    return P


def read_samples(path):
    import csv
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"sample sheet is empty: {path}")
    needed = {"cohort", "sample"}
    missing = needed - set(rows[0])
    if missing:
        raise ValueError(f"sample sheet lacks columns: {', '.join(sorted(missing))}")
    return rows


def bam_problem(path):
    base = os.path.basename(path)
    if ".tmp." in base:
        return "points at a STAR temp shard"
    if not os.path.exists(path):
        return "does not exist"
    if os.path.getsize(path) < len(BGZF_EOF):
        return "is too small to be a BAM"
    with open(path, "rb") as fh:
        fh.seek(-len(BGZF_EOF), os.SEEK_END)
        if fh.read(len(BGZF_EOF)) != BGZF_EOF:
            return "is missing the BGZF EOF block (truncated)"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--samples")
    args = ap.parse_args()

    errors, warnings = [], []

    cfg = load_yaml(args.config)
    outdir = cfg.get("outdir", "results")
    samples_file = args.samples or cfg.get("samples", "config/samples.tsv")

    # 1. references
    P = reference_paths(cfg)
    for key in REQUIRED_REFS:
        p = P.get(key)
        if not p:
            errors.append(f"paths.{key} is not set")
        elif not os.path.exists(p):
            errors.append(f"paths.{key} does not exist: {p}")
        elif os.path.getsize(p) == 0:
            errors.append(f"paths.{key} is empty: {p}")

    # 2. output location
    parent = os.path.dirname(os.path.abspath(outdir)) or "."
    if not os.path.isdir(parent):
        errors.append(f"outdir parent does not exist: {parent}")
    elif not os.access(parent, os.W_OK):
        errors.append(f"outdir parent is not writable: {parent}")

    # 3. sample sheet and BAMs
    rows = []
    if not os.path.exists(samples_file):
        errors.append(f"sample sheet does not exist: {samples_file}")
    else:
        try:
            rows = read_samples(samples_file)
        except ValueError as exc:
            errors.append(str(exc))
    if rows:
        names = [r["sample"] for r in rows]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            errors.append(f"duplicate sample names ({len(dup)}): {', '.join(dup[:5])}")
        bad = 0
        for r in rows:
            has_fq = bool(r.get("fq1"))
            bam = r.get("bam") or ""
            if not has_fq and not bam:
                errors.append(f"{r['cohort']}/{r['sample']}: neither bam nor fq1 set")
                continue
            if has_fq:
                for key in ("fq1", "fq2"):
                    fq = r.get(key) or ""
                    if fq and not os.path.exists(fq):
                        errors.append(f"{r['sample']}: {key} does not exist: {fq}")
                continue
            why = bam_problem(bam)
            if why:
                bad += 1
                if bad <= 10:
                    errors.append(f"{r['cohort']}/{r['sample']}: BAM {why}: {bam}")
        if bad > 10:
            errors.append(f"... and {bad - 10} more BAM problems")

    # 4. temp roots
    for root in cfg.get("tmp_roots") or []:
        path = root.get("path", "")
        if not os.path.isdir(path):
            errors.append(f"tmp root does not exist: {path}")
        elif not os.access(path, os.W_OK):
            errors.append(f"tmp root is not writable: {path}")
        else:
            free = shutil.disk_usage(path).free // 2**30
            warnings.append(f"tmp root {path}: {free} GiB free")

    # 5. container binds vs BAM locations
    binds = list((P.get("bind_paths") or []))
    outside = set()
    for r in rows:
        bam = r.get("bam") or ""
        if not bam:
            continue
        if not any(bam == b or bam.startswith(b.rstrip("/") + "/") for b in binds):
            outside.add(os.path.dirname(bam))
    if outside:
        warnings.append(
            f"{len(outside)} BAM directories are outside paths.bind_paths; the "
            "workflow derives these binds automatically, but confirm containers "
            "can read them (see bam_bind_dirs in common.smk)"
        )

    # 6. ERVmap provenance
    # A raw ERVmap table without its normalised counterpart makes the aggregate
    # silently write ervmap_support = 0 (it guards with os.path.exists), and an
    # aggregation shard older than the normalised tables keeps the stale zero.
    # Both were observed on 2026-12-09: 891 samples had raw results, no
    # normalised table, and shards from an earlier run reported no ERVmap layer.
    raw_hits = norm_hits = 0
    stale_cohorts = set()
    shard_dir = (P.get("aggregate_shard_dir")
                 or os.path.join(outdir, "aggregate", "shards"))
    for r in rows:
        cohort, sample = r["cohort"], r["sample"]
        raw = os.path.join(outdir, "ervmap_raw", cohort, f"{sample}ERVresults.txt")
        if not os.path.exists(raw):
            continue
        raw_hits += 1
        norm = os.path.join(outdir, "ervmap", cohort, sample, f"{sample}.locus.tsv")
        if not os.path.exists(norm):
            continue
        norm_hits += 1
        shard = os.path.join(shard_dir, f"{cohort}.evid.tsv.gz")
        if os.path.exists(shard) and os.path.getmtime(shard) < os.path.getmtime(norm):
            stale_cohorts.add(cohort)
    if raw_hits and norm_hits < raw_hits:
        warnings.append(
            f"{raw_hits - norm_hits}/{raw_hits} samples have raw ERVmap results "
            "but no normalised table; aggregation would record ervmap_support=0 "
            "for them (run `snakemake ervmap <targets>` or the full `all`)"
        )
    if stale_cohorts:
        warnings.append(
            f"{len(stale_cohorts)} aggregation shard(s) are older than their "
            "ERVmap inputs and still carry the previous ERVmap column: "
            + ", ".join(sorted(stale_cohorts)[:5])
        )

    for w in warnings:
        print(f"WARN  {w}")
    for e in errors:
        print(f"ERROR {e}")
    if errors:
        print(f"\npreflight failed: {len(errors)} error(s), {len(warnings)} warning(s)")
        return 1
    print(f"\npreflight ok: {len(rows)} samples, {len(warnings)} warning(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
