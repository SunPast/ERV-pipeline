#!/usr/bin/env python3
"""Aggregate the tools' outputs into a unified long table + subfamily evidence table.

Two modes, so an interrupted aggregation loses one cohort instead of everything:

  aggregate_expression.py shard OUTDIR SAMPLES_TSV LOCUS_MAP ERVMAP_MAP \
                           MIN_COUNT COHORT SHARD_DIR
      Write SHARD_DIR/<cohort>.long.tsv.gz, .qc.tsv, .evid.tsv.gz

  aggregate_expression.py merge OUTDIR SAMPLES_TSV MIN_COUNT SHARD_DIR
      Concatenate the per-cohort shards into
        aggregate/erv_expression_long.tsv.gz
        aggregate/erv_subfamily_evidence.tsv.gz
        aggregate/qc_per_sample.tsv

Unified long table columns:
  tool, cohort, sample, level(locus|subfamily), feature, region_type, count, milli_div

milli_div (RepeatMasker divergence, per mille) is a property of the locus, not of
the tool, so it is filled at locus level only, by joining the locus map. It is
left empty at subfamily level: a subfamily spans a wide divergence range, so a
single summary number would be misleading. ERVmap loci are curated proviruses,
not rmsk copies, so they get no milli_div either.

Subfamily evidence table columns:
  cohort, subfamily, region_type, n_tools_support, ervmap_support

Parsing notes (all verified against real output files):
  * Telescope report : col0 = locus id, col2 = final_count; first line is "## RunInfo".
  * TEcount cntTable : "<locus>:<Family>:<Class>\\t<count>"; gene rows are quoted ids.
  * SQuIRE TEcounts  : col3 = TE_ID (chr|start|end|Subfamily:Family:Class|milliDiv|strand),
                       col15 = tot_counts.
  * SQuIRE subFcounts: col2 = Subfamily:Family:Class, col6 = tot_counts.
  * ERVmap           : normalized by normalize_ervmap.py to locus_id / count.

Only ERV features (those present in the locus map) are written; SQuIRE also
reports non-ERV repeat subfamilies and those are dropped here on purpose.
"""
import collections
import csv
import glob
import gzip
import os
import sys

LONG_HEADER = "tool\tcohort\tsample\tlevel\tfeature\tregion_type\tcount\tmilli_div\n"
QC_HEADER = "tool\tcohort\tsample\ttotal_counts\tn_positive_loci\tflag\n"
EVID_HEADER = "cohort\tsubfamily\tregion_type\tn_tools_support\tervmap_support\n"


def squire_locus_id(te_id):
    """chr|start|end|Subfamily:Family:Class|milliDiv|strand -> canonical locus_id"""
    p = te_id.split("|")
    if len(p) < 6:
        return None
    chrom, start, end, subf, _md, strand = p[0], p[1], p[2], p[3], p[4], p[5]
    return f"{subf.split(':')[0]}__{chrom}_{start}_{end}_{strand}"


class Reference:
    def __init__(self, locus_map, ervmap_map):
        self.locus2sf = {}
        self.locus_md = {}
        self.erv_subfamilies = set()
        for r in csv.DictReader(open(locus_map), delimiter="\t"):
            self.locus2sf[r["locus_id"]] = (r["subfamily"], r["region_type"])
            self.locus_md[r["locus_id"]] = r.get("milli_div", "")
            self.erv_subfamilies.add(r["subfamily"])
        self.erv2sf = {}
        for r in csv.DictReader(open(ervmap_map), delimiter="\t"):
            self.erv2sf[r["ervmap_id"]] = r["int_model"] or r["fallback_subfamily"]


def write_shard(outdir, samples, ref, min_count, cohort, shard_dir):
    """Stream one cohort's rows to disk; keep only counters in memory."""
    os.makedirs(shard_dir, exist_ok=True)
    long_path = os.path.join(shard_dir, f"{cohort}.long.tsv.gz")
    qc = collections.defaultdict(lambda: [0.0, 0])
    sup = collections.defaultdict(set)
    n_rows = 0

    with gzip.open(long_path, "wt") as fo:
        fo.write(LONG_HEADER)

        def emit(tool, cohort, sample, level, feature, reg, count, md=""):
            nonlocal n_rows
            fo.write(f"{tool}\t{cohort}\t{sample}\t{level}\t{feature}\t{reg}\t{count}\t{md}\n")
            n_rows += 1
            if level == "locus":
                k = (tool, cohort, sample)
                qc[k][0] += float(count)
                if float(count) > 0:
                    qc[k][1] += 1
            elif float(count) >= min_count:
                sup[(cohort, feature)].add(tool)

        for s in samples:
            if s["cohort"] != cohort:
                continue
            sample = s["sample"]
            subsum = collections.defaultdict(float)

            # ---- Telescope (locus) ----
            rep = f"{outdir}/telescope/{cohort}/{sample}/{sample}.report.tsv"
            if os.path.exists(rep):
                with open(rep) as fh:
                    for line in fh:
                        if line.startswith("#") or line.startswith("transcript\t"):
                            continue
                        f = line.rstrip("\n").split("\t")
                        if len(f) < 3:
                            continue
                        gid, cnt = f[0], float(f[2])
                        if gid not in ref.locus2sf:
                            continue
                        sf, reg = ref.locus2sf[gid]
                        emit("telescope", cohort, sample, "locus", gid, reg, cnt,
                             ref.locus_md.get(gid, ""))
                        subsum[("telescope", sf, reg)] += cnt

            # ---- TEtranscripts / TEcount (locus) ----
            cnt_tbl = f"{outdir}/tetranscripts/{cohort}/{sample}/{sample}.cntTable"
            if os.path.exists(cnt_tbl):
                with open(cnt_tbl) as fh:
                    next(fh, None)
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        if len(f) < 2:
                            continue
                        name = f[0].strip('"').split(":")[0]
                        if name not in ref.locus2sf:
                            continue
                        sf, reg = ref.locus2sf[name]
                        cnt = float(f[1])
                        if cnt <= 0:
                            continue
                        emit("tetranscripts", cohort, sample, "locus", name, reg, cnt,
                             ref.locus_md.get(name, ""))
                        subsum[("tetranscripts", sf, reg)] += cnt

            # ---- SQuIRE locus level ----
            sq_te = f"{outdir}/squire/{cohort}/{sample}/{sample}_TEcounts.txt"
            if os.path.exists(sq_te):
                with open(sq_te) as fh:
                    next(fh, None)
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        if len(f) < 16:
                            continue
                        lid = squire_locus_id(f[3])
                        if lid not in ref.locus2sf:
                            continue
                        sf, reg = ref.locus2sf[lid]
                        emit("squire", cohort, sample, "locus", lid, reg, float(f[15]),
                             ref.locus_md.get(lid, ""))

            # ---- SQuIRE subfamily level ----
            sq_sf = f"{outdir}/squire/{cohort}/{sample}/{sample}_subFcounts.txt"
            if os.path.exists(sq_sf):
                with open(sq_sf) as fh:
                    next(fh, None)
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        if len(f) < 7:
                            continue
                        sf = f[2].split(":")[0]
                        if sf not in ref.erv_subfamilies:
                            continue
                        reg = "internal" if sf.endswith("-int") else "ltr"
                        emit("squire", cohort, sample, "subfamily", sf, reg, float(f[6]))

            # ---- ERVmap (locus; subfamily from the mapping table) ----
            ev = f"{outdir}/ervmap/{cohort}/{sample}/{sample}.locus.tsv"
            if os.path.exists(ev):
                with open(ev) as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        cnt = float(r["count"])
                        emit("ervmap", cohort, sample, "locus", r["locus_id"], "", cnt)
                        sf = ref.erv2sf.get(r["locus_id"], r["subfamily"])
                        if sf:
                            reg = "internal" if sf.endswith("-int") else "ltr"
                            subsum[("ervmap", sf, reg)] += cnt

            for (tool, sf, reg), v in subsum.items():
                emit(tool, cohort, sample, "subfamily", sf, reg, v)

    with open(os.path.join(shard_dir, f"{cohort}.qc.tsv"), "w") as fq:
        fq.write(QC_HEADER)
        for (tool, coh, sample), (tot, npos) in sorted(qc.items()):
            flag = "ZERO_COUNTS" if tot <= 0 else ("LOW_COUNTS" if tot < 1000 else "OK")
            fq.write(f"{tool}\t{coh}\t{sample}\t{tot:.1f}\t{npos}\t{flag}\n")

    with gzip.open(os.path.join(shard_dir, f"{cohort}.evid.tsv.gz"), "wt") as fe:
        fe.write(EVID_HEADER)
        rows = []
        for (coh, sf), tools in sup.items():
            n = len(tools - {"ervmap"})
            e = 1 if "ervmap" in tools else 0
            reg = "internal" if sf.endswith("-int") else "ltr"
            rows.append((coh, sf, reg, n, e))
        for coh, sf, reg, n, e in sorted(rows):
            fe.write(f"{coh}\t{sf}\t{reg}\t{n}\t{e}\n")

    print(f"cohort={cohort} long_rows={n_rows} evidence={len(sup)}", file=sys.stderr)


def merge(outdir, samples_tsv, shard_dir):
    """Concatenate shards. QC and evidence are small and re-sorted for stability."""
    cohorts = []
    for s in csv.DictReader(open(samples_tsv), delimiter="\t"):
        if s["cohort"] not in cohorts:
            cohorts.append(s["cohort"])

    os.makedirs(f"{outdir}/aggregate", exist_ok=True)
    long_out = f"{outdir}/aggregate/erv_expression_long.tsv.gz"
    with gzip.open(long_out, "wt") as fo:
        fo.write(LONG_HEADER)
        for cohort in cohorts:
            path = os.path.join(shard_dir, f"{cohort}.long.tsv.gz")
            if not os.path.exists(path):
                raise SystemExit(f"missing shard for cohort {cohort}: {path}")
            with gzip.open(path, "rt") as fi:
                next(fi, None)
                for line in fi:
                    fo.write(line)

    qc_rows = []
    for cohort in cohorts:
        path = os.path.join(shard_dir, f"{cohort}.qc.tsv")
        with open(path) as fq:
            next(fq, None)
            qc_rows.extend(fq)
    with open(f"{outdir}/aggregate/qc_per_sample.tsv", "w") as fq:
        fq.write(QC_HEADER)
        for line in sorted(qc_rows):
            fq.write(line)

    ev_rows = []
    for cohort in cohorts:
        path = os.path.join(shard_dir, f"{cohort}.evid.tsv.gz")
        with gzip.open(path, "rt") as fe:
            next(fe, None)
            ev_rows.extend(fe)
    with gzip.open(f"{outdir}/aggregate/erv_subfamily_evidence.tsv.gz", "wt") as fe:
        fe.write(EVID_HEADER)
        for line in sorted(ev_rows):
            fe.write(line)

    print(f"merged cohorts={len(cohorts)} qc_rows={len(qc_rows)} evidence={len(ev_rows)}",
          file=sys.stderr)


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    mode = sys.argv[1]
    if mode == "shard":
        if len(sys.argv) != 9:
            raise SystemExit("usage: shard OUTDIR SAMPLES LOCUS_MAP ERVMAP_MAP "
                             "MIN_COUNT COHORT SHARD_DIR")
        outdir, samples_tsv, locus_map, ervmap_map, min_count, cohort, shard_dir = \
            sys.argv[2:9]
        samples = list(csv.DictReader(open(samples_tsv), delimiter="\t"))
        write_shard(outdir, samples, Reference(locus_map, ervmap_map),
                    float(min_count), cohort, shard_dir)
    elif mode == "merge":
        if len(sys.argv) != 6:
            raise SystemExit("usage: merge OUTDIR SAMPLES MIN_COUNT SHARD_DIR")
        outdir, samples_tsv, _min_count, shard_dir = sys.argv[2:6]
        merge(outdir, samples_tsv, shard_dir)
    else:
        raise SystemExit(f"unknown mode {mode!r}; use 'shard' or 'merge'")


if __name__ == "__main__":
    main()
