# -----------------------------------------------------------------------------
# Shared variables and functions
# -----------------------------------------------------------------------------
import os
import math
import shutil
import zlib
import pandas as pd

OUTDIR = config["outdir"]
# `paths:` is optional: config/config.minimal.yaml ships it commented out, and
# a config that only sets `refdir` must not fail on `dict(None)`.
P = dict(config.get("paths") or {})

# -----------------------------------------------------------------------------
# Path resolution
#
# config/config.minimal.yaml only asks for `refdir`; the reference files are
# derived from it. Explicitly listed paths always win, so an existing full
# config keeps working unchanged. Anything still missing is reported up front
# instead of failing later inside a rule.
# -----------------------------------------------------------------------------
REFDIR = P.get("refdir") or config.get("refdir")

_DERIVED = {
    "genome_fa":       "genome.fa",
    "gene_gtf":        "gencode.v34.annotation.gtf",
    "rmsk_table":      "rmsk.txt",
    "te_gtf_official": "TEtranscripts_hg38_rmsk_TE.gtf.gz",
    "star_index":      "star_index",
}
if REFDIR:
    for _key, _fname in _DERIVED.items():
        P.setdefault(_key, f"{REFDIR}/{_fname}")
P.setdefault("annotation_dir", f"{OUTDIR}/annotation")

# Binaries are given as a directory holding the executable. When a config does
# not name one, fall back to whatever is on PATH: a minimal config should not
# have to know where conda installed the tool.
_BINARIES = {
    "fastp_bin":        ("fastp",),
    "star_bin":         ("STAR",),
    "samtools_bin":     ("samtools",),
    "featurecounts_bin": ("featureCounts",),
    "telescope_bin":    ("telescope",),
    "apptainer_bin":    ("apptainer", "singularity"),
}
for _key, _names in _BINARIES.items():
    if P.get(_key):
        continue
    for _name in _names:
        _exe = shutil.which(_name)
        if _exe:
            P[_key] = os.path.dirname(_exe)
            break

_REQUIRED = ["genome_fa", "gene_gtf", "rmsk_table", "te_gtf_official"]
_missing = [_k for _k in _REQUIRED if not P.get(_k)]
if _missing:
    raise ValueError(
        "Missing reference paths: " + ", ".join(_missing) +
        ". Set `refdir:` in config/config.yaml (see config/config.minimal.yaml), "
        "or list these paths explicitly under `paths:`."
    )

SAMPLES_FILE = config.get("samples", "config/samples.example.tsv")
_samples = pd.read_csv(SAMPLES_FILE, sep="\t", dtype=str).fillna("")
SAMPLES = _samples.to_dict("records")

# Turn the remaining late failures (a KeyError inside a rule, or a container
# path that does not exist) into one message naming every missing entry.
_TOOLS = config.get("tools", {})
_NEEDS_FQ = any(s.get("fq1") for s in SAMPLES)
_PROBLEMS = []
if _NEEDS_FQ and not P.get("star_index"):
    _PROBLEMS.append("paths.star_index (required because samples.tsv has fq1)")
if _NEEDS_FQ and not os.path.exists(f"{P.get('star_bin', '/usr/bin')}/STAR"):
    _PROBLEMS.append("paths.star_bin (STAR not found on PATH either)")
if _TOOLS.get("tetranscripts", {}).get("run", True) and not P.get("tetranscripts_sif"):
    _PROBLEMS.append("paths.tetranscripts_sif (container image or sandbox dir)")
if _TOOLS.get("squire", {}).get("run", True) and not P.get("squire_sif"):
    _PROBLEMS.append("paths.squire_sif (container image or sandbox dir)")
if (_TOOLS.get("squire", {}).get("run", True)
        or _TOOLS.get("tetranscripts", {}).get("run", True)) and not P.get("apptainer_bin"):
    _PROBLEMS.append("paths.apptainer_bin (apptainer/singularity not found on PATH either)")
if _TOOLS.get("gene_counts", {}).get("run", True) and not P.get("featurecounts_bin"):
    _PROBLEMS.append("paths.featurecounts_bin (featureCounts not found on PATH either)")
for _key in ("genome_fa", "gene_gtf", "rmsk_table", "te_gtf_official",
             "star_index", "tetranscripts_sif", "squire_sif"):
    _val = P.get(_key)
    if _val and not os.path.exists(_val):
        _PROBLEMS.append(f"paths.{_key} -> {_val} (does not exist)")
if _PROBLEMS:
    raise ValueError(
        "The configuration is missing or points at absent entries:\n  - "
        + "\n  - ".join(_PROBLEMS)
        + "\nSee config/config.minimal.yaml for the expected layout."
    )

def sdir(tool, cohort, sample):
    return f"{OUTDIR}/{tool}/{cohort}/{sample}"

def cohort_dir(tool, cohort):
    return f"{OUTDIR}/{tool}/{cohort}"

# -----------------------------------------------------------------------------
# BAM input validation
#
# Two failure modes hit the 2026-10 run and silently produced unusable counts:
#   1. samples.tsv resolving to a STAR intermediate (`*.tmp.NNNN.bam`) instead
#      of the final sorted BAM -> ~1/30 of the reads (916 genes detected);
#   2. a "final" BAM that was actually truncated (no BGZF EOF block), which
#      featureCounts rejects and htslib-based tools read to the truncation point.
# Both are cheap to detect up front: suffix check plus the 28-byte EOF marker.
# -----------------------------------------------------------------------------
_BGZF_EOF = bytes.fromhex(
    "1f8b08040000000000ff0600424302001b0003000000000000000000"
)
_BAM_OK = {}

def check_bam(path):
    if path in _BAM_OK:
        return _BAM_OK[path]
    base = os.path.basename(path)
    if ".tmp." in base:
        raise ValueError(
            f"BAM points at a STAR temp shard, not a final BAM: {path}"
        )
    if not os.path.exists(path):
        raise FileNotFoundError(f"BAM does not exist: {path}")
    with open(path, "rb") as fh:
        fh.seek(-len(_BGZF_EOF), os.SEEK_END)
        if fh.read(len(_BGZF_EOF)) != _BGZF_EOF:
            raise ValueError(
                "BAM is missing the BGZF EOF block (truncated or still being "
                f"written): {path}"
            )
    _BAM_OK[path] = True
    return True

def aligned_bam(cohort, sample):
    """BAM produced by this pipeline's fastp -> STAR -> samtools stage."""
    return f"{OUTDIR}/bam/{cohort}/{sample}/{sample}.sorted.bam"

# Sampler: Snakemake 8 uses input functions; here we keep a 7/8-compatible lambda form
def bam_of(wildcards):
    s = next(s for s in SAMPLES if s["sample"] == wildcards.sample)
    if s.get("fq1"):
        return aligned_bam(s["cohort"], s["sample"])
    check_bam(s["bam"])
    return s["bam"]

def fq_of(wildcards):
    s = next(s for s in SAMPLES if s["sample"] == wildcards.sample)
    return s["fq1"], s["fq2"]

def run_env():
    """Export the bin directory containing telescope/samtools (same env)"""
    return f"export PATH={P['telescope_bin']}:$PATH && "

def apptainer():
    return f"{P['apptainer_bin']}/apptainer"


# -----------------------------------------------------------------------------
# Container binds
#
# BAMs of a real cohort run live in several trees (/data/data2/..., an external
# /data3/dingjia/repaired/..., a re-sorted copy under the run directory, ...).
# A hard-coded bind_paths list silently hides any tree it does not mention, and
# the failure appears inside the container as `samtools: No such file` after the
# job has already started. Derive the missing binds from the sample sheet.
# -----------------------------------------------------------------------------
def _prune_nested(paths):
    out = []
    for p in sorted({x.rstrip("/") for x in paths if x}):
        if any(p == q or p.startswith(q + "/") for q in out):
            continue
        out.append(p)
    return out


def bam_bind_dirs(depth=3):
    """BAM trees not covered by paths.bind_paths (first `depth` components)."""
    configured = [x.rstrip("/") for x in P.get("bind_paths", [])]
    dirs = []
    for s in SAMPLES:
        bam = s.get("bam") or ""
        if not bam:
            continue
        parts = os.path.dirname(bam).strip("/").split("/")
        dirs.append("/" + "/".join(parts[:depth]))
    missing = [d for d in dirs
               if not any(d == c or d.startswith(c + "/") for c in configured)]
    return _prune_nested(missing)


def output_bind_dirs():
    """Real trees behind symlinked cohort directories, which need a rw bind.

    After the raw release migration every `<OUTDIR>/<tool>/<cohort>` is a symlink
    into the release tree. A read-only bind of OUTDIR exposes the link itself but
    not its target inside the container, so the output directory looks missing
    and TEcount/SQuIRE die at their final `os.chdir(outdir)` after hours of work.
    """
    targets = []
    for tool in ("telescope", "tetranscripts", "squire", "ervmap", "gene_counts"):
        d = f"{OUTDIR}/{tool}"
        if not os.path.isdir(d):
            continue
        for name in os.listdir(d):
            p = os.path.join(d, name)
            if os.path.islink(p):
                targets.append(os.path.dirname(os.path.realpath(p)))
    if not targets:
        return []
    common = os.path.commonpath(targets)
    return _prune_nested(targets) if common in ("", "/") else [common]


def bind_args():
    """`--bind ...:ro` for the configured roots plus the derived BAM trees.

    The release tree that symlinked cohort directories point at is bound
    read-write; it is where the tools actually write their outputs.
    """
    all_dirs = list(P.get("bind_paths", [])) + bam_bind_dirs()
    rw_dirs = output_bind_dirs()
    ro_dirs = [d for d in _prune_nested(all_dirs)
               if not any(d == r or d.startswith(r + "/") for r in rw_dirs)]
    parts = [f"--bind {d}:{d}:ro" for d in ro_dirs]
    parts += [f"--bind {d}:{d}" for d in rw_dirs]
    return " ".join(parts)

# -----------------------------------------------------------------------------
# Temporary-file placement
#
# Each of the three tools writes GB-scale scratch files. Putting all of them on
# one HDD at high concurrency collapses that disk to ~46 MB/s (measured
# 2026-10-28). config["tmp_roots"] lists candidate roots with a share and the
# Snakemake resource name that limits how many jobs may use that root at once.
# The assignment is a hash of the sample name, so it does not change between
# runs and a resumed run puts a sample in the same place.
# -----------------------------------------------------------------------------
TMP_ROOTS = config.get("tmp_roots", [])
TMP_GB = config.get("resources", {}).get("tmp_gb_per_job", 6)
# Temp size tracks the BAM size. 3.5x is the measured worst case (collate and
# the TEcount sort alive together); lower it only after watching your own peak,
# because under-reserving /dev/shm makes intermediate files disappear mid-run.
TMP_MULT = float(config.get("resources", {}).get("tmp_bam_multiplier", 3.5))
TMP_MIN = int(config.get("resources", {}).get("tmp_gb_min", 6))


def tmp_root_index(sample):
    if not TMP_ROOTS:
        return None
    weights = [max(1, int(round(r["share"] * 1000))) for r in TMP_ROOTS]
    h = zlib.crc32(sample.encode()) % sum(weights)
    acc = 0
    for i, w in enumerate(weights):
        acc += w
        if h < acc:
            return i
    return len(TMP_ROOTS) - 1


def tmp_dir(wildcards):
    idx = tmp_root_index(wildcards.sample)
    if idx is None:
        return f"{OUTDIR}/_tmp/{wildcards.sample}"
    return f"{TMP_ROOTS[idx]['path']}/{wildcards.sample}"


def tmp_gb(wildcards):
    """Charge this job's temp budget to its root's resource counter only.

    A flat budget is wrong: measured usage ranges from 3.5 GB (small BAM) to
    16.6 GB (5 GB BAM, telescope collate + TEcount sort alive together), so a
    flat 6 GB per job over-subscribed /dev/shm and the tmpfs filled up, which
    made intermediate bed files disappear mid-run. Temp size tracks the BAM
    size, so it is estimated from it: ~3.5x the input BAM, floor 6 GB.
    """
    idx = tmp_root_index(wildcards.sample)
    if idx is None:
        return {}
    return {TMP_ROOTS[idx]["resource"]: sample_tmp_gb(wildcards.sample)}


_BAM_GB = {}


def sample_tmp_gb(sample):
    if sample not in _BAM_GB:
        bam = next((s["bam"] for s in SAMPLES if s["sample"] == sample), None)
        gb = os.path.getsize(bam) / 2**30 if bam and os.path.exists(bam) else 2.0
        _BAM_GB[sample] = max(TMP_MIN, int(math.ceil(TMP_MULT * gb)))
    return _BAM_GB[sample]


def tmp_shm_gb(wildcards):
    return tmp_gb(wildcards).get("shm_gb", 0)


def tmp_hdd_gb(wildcards):
    return tmp_gb(wildcards).get("hdd_gb", 0)


def tmp_hdd2_gb(wildcards):
    return tmp_gb(wildcards).get("hdd2_gb", 0)

def external_gene_outputs():
    """Long table of imported gene counts, only when an external dir is set."""
    if not P.get("external_gene_dir"):
        return []
    return [f"{OUTDIR}/gene_expression/external_counts.tsv.gz"]


def gene_count_outputs():
    """Per-sample featureCounts outputs, used as the merge rule's input."""
    if not config["tools"].get("gene_counts", {}).get("run"):
        return []
    return [f"{OUTDIR}/gene_counts/{s['cohort']}/{s['sample']}/"
            f"{s['sample']}_featureCounts.txt" for s in SAMPLES]


def tool_outputs_for(cohort):
    """Per-sample outputs of one cohort (input of one aggregation shard)."""
    out = []
    for s in SAMPLES:
        if s["cohort"] != cohort:
            continue
        smp = s["sample"]
        if config["tools"]["tetranscripts"]["run"]:
            out.append(f"{OUTDIR}/tetranscripts/{cohort}/{smp}/{smp}.cntTable")
        if config["tools"]["telescope"]["run"]:
            out.append(f"{OUTDIR}/telescope/{cohort}/{smp}/{smp}.report.tsv")
        if config["tools"]["squire"]["run"]:
            out.append(f"{OUTDIR}/squire/{cohort}/{smp}/{smp}_subFcounts.txt")
        # ERVmap is imported, not rerun, but its normalised table must exist
        # before aggregation, otherwise the ERVmap column silently stays empty.
        raw = f"{OUTDIR}/ervmap_raw/{cohort}/{smp}ERVresults.txt"
        if os.path.exists(raw):
            out.append(f"{OUTDIR}/ervmap/{cohort}/{smp}/{smp}.locus.tsv")
    return out


COHORTS = sorted({s["cohort"] for s in SAMPLES})


def all_tool_outputs():
    """Per-sample outputs of the three rerun tools, used to wire the aggregate step."""
    out = []
    for cohort in COHORTS:
        out.extend(tool_outputs_for(cohort))
    return out
