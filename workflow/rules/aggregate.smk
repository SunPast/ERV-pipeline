# -----------------------------------------------------------------------------
# Aggregation layer: four tools -> unified long table + subfamily evidence table
#
# Why not compute on the frontend:
#   The unified long table has tens of millions of rows, so the frontend cannot aggregate it on the fly; the evidence table
#   also uses cross-tool definitions and must be fixed in the backend, otherwise the numbers change on every refresh.
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# Standard tables consumed by the database loader
#
# The SQL side (ERV-data/rerun_out/db_load/build_import_csvs.sh) reads one CSV
# per tool/level, not the unified long table. This rule emits those files with
# unified names so only the paths in the loader need updating, not its logic.
# -----------------------------------------------------------------------------
rule export_standard:
    input:
        samples = SAMPLES_FILE,
        locus_map = f"{OUTDIR}/annotation/te_locus_map.tsv",
        ervmap_map = f"{OUTDIR}/annotation/ervmap_provirus_map.tsv",
        long = f"{OUTDIR}/aggregate/erv_expression_long.tsv.gz",
    output:
        directory(f"{OUTDIR}/standard"),
    params:
        outdir = OUTDIR,
        stddir = f"{OUTDIR}/standard",
        script = "workflow/scripts/export_standard.py",
    log:
        f"{OUTDIR}/aggregate/export_standard.log",
    shell:
        "mkdir -p {params.stddir} && python {params.script} {params.outdir} "
        "{input.samples} {input.locus_map} {input.ervmap_map} {params.stddir} 2> {log}"

# Shards default next to the final tables. On a host where outdir is a single
# HDD, point `paths.aggregate_shard_dir` at another disk (or /dev/shm): shards
# run concurrently and 30 writers on one spinning disk collapse to ~6% CPU each.
SHARD_DIR = P.get("aggregate_shard_dir") or f"{OUTDIR}/aggregate/shards"
LONG_PARTS = [f"{SHARD_DIR}/{c}.long.tsv.gz" for c in COHORTS]
QC_PARTS = [f"{SHARD_DIR}/{c}.qc.tsv" for c in COHORTS]
EVID_PARTS = [f"{SHARD_DIR}/{c}.evid.tsv.gz" for c in COHORTS]

# One shard per cohort. Aggregation used to read every sample and write the
# final tables at the very end, so a kill at hour N lost all of it (happened
# twice on this cohort). Shards are independent and restartable; the merge is
# cheap and streams the shards instead of holding them in memory.
rule aggregate_shard:
    input:
        samples = SAMPLES_FILE,
        locus_map = f"{OUTDIR}/annotation/te_locus_map.tsv",
        ervmap_map = f"{OUTDIR}/annotation/ervmap_provirus_map.tsv",
        tool_outputs = lambda wc: tool_outputs_for(wc.cohort),
    output:
        long = f"{SHARD_DIR}/{{cohort}}.long.tsv.gz",
        qc = f"{SHARD_DIR}/{{cohort}}.qc.tsv",
        evid = f"{SHARD_DIR}/{{cohort}}.evid.tsv.gz",
    wildcard_constraints:
        cohort = "[^/]+",
    params:
        outdir = OUTDIR,
        min_count = config["filter"]["min_count"],
        shard_dir = SHARD_DIR,
        script = "workflow/scripts/aggregate_expression.py",
    log:
        f"{SHARD_DIR}/{{cohort}}.log",
    shell:
        "python {params.script} shard {params.outdir} {input.samples} "
        "{input.locus_map} {input.ervmap_map} {params.min_count} "
        "{wildcards.cohort} {params.shard_dir} 2> {log}"

rule aggregate_expression:
    input:
        samples = SAMPLES_FILE,
        long = LONG_PARTS,
        qc = QC_PARTS,
        evid = EVID_PARTS,
    output:
        long = f"{OUTDIR}/aggregate/erv_expression_long.tsv.gz",
        evid = f"{OUTDIR}/aggregate/erv_subfamily_evidence.tsv.gz",
        qc = f"{OUTDIR}/aggregate/qc_per_sample.tsv",
    params:
        outdir = OUTDIR,
        min_count = config["filter"]["min_count"],
        shard_dir = SHARD_DIR,
        script = "workflow/scripts/aggregate_expression.py",
    log:
        f"{OUTDIR}/aggregate/aggregate.log",
    shell:
        "python {params.script} merge {params.outdir} {input.samples} "
        "{params.min_count} {params.shard_dir} 2> {log}"
