#!/usr/bin/env python3
"""Estimate one size factor per sample for the gene expression tables.

Why a separate file: a raw count is only comparable across samples after
dividing by a sample-level factor, and the ERV size factors must NOT be reused
here. The ERV factors are estimated from ERV counts; applying them to gene
counts would import the ERV composition of each library into the gene layer.

Method: a DESeq2-style median-of-ratios estimator over all-positive genes,
estimated **within each cohort**.  For each gene with a nonzero count in every
sample of that cohort, the script computes its geometric mean; each sample
factor is the median of count / geometric-mean ratios, computed in log space
and exponentiated back.  This is a transparent Python implementation of the
poscounts-style estimator, not a call to DESeq2, and is not claimed to reproduce
DESeq2 exactly.  If fewer than 100 such genes exist, the script falls back to
library-size normalisation and records `method = library_size`; the median-ratio
path records `method = median_ratio_all_positive`.

Per-cohort (not pooled) is deliberate: the factor is a within-cohort scale, so
it cannot absorb another cohort's ERV composition. Cross-cohort comparisons are
made on effect sizes (HR / logFC), not on absolute norm_count.

Usage:
  compute_gene_factors.py OUTDIR SAMPLES_TSV

Output:
  OUTDIR/gene_expression/sample_gene_factor.tsv
    cohort, sample, total_gene_count, n_genes_detected, gene_size_factor, method

The value written is the factor a count must be divided by:
  norm_count = count / gene_size_factor
"""
import csv
import gzip
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

outdir, samples_tsv = sys.argv[1:3]

samples = list(csv.DictReader(open(samples_tsv), delimiter="\t"))
by_cohort = defaultdict(list)
order = []
for s in samples:
    by_cohort[s["cohort"]].append(s["sample"])
    order.append((s["cohort"], s["sample"]))

mat_dir = os.path.join(outdir, "gene_expression", "matrices")
out_path = os.path.join(outdir, "gene_expression", "sample_gene_factor.tsv")
rows = []

for cohort in sorted(by_cohort):
    path = os.path.join(mat_dir, f"{cohort}.counts.tsv.gz")
    if not os.path.exists(path):
        continue
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    df = pd.read_csv(path, sep="\t", index_col=0,
                     dtype={c: np.int64 for c in header[1:]})
    keep = [s for s in by_cohort[cohort] if s in df.columns]
    if not keep:
        continue
    df = df[keep]

    total = df.sum(axis=0)
    detected = (df > 0).sum(axis=0)
    all_pos = df[(df > 0).all(axis=1)]
    if all_pos.shape[0] >= 100:
        method = "median_ratio_all_positive"
        log_geo = np.log(all_pos).mean(axis=1)
        ratios = np.log(all_pos).sub(log_geo, axis=0)
        factors = np.exp(ratios.median(axis=0))
    else:
        method = "library_size"
        factors = total / total.median()

    for s in keep:
        rows.append((cohort, s, int(total[s]), int(detected[s]),
                     f"{factors[s]:.6f}", method))
    print(f"[factors] {cohort}: {len(keep)} samples, method={method}, "
          f"genes positive in all: {all_pos.shape[0]}", file=sys.stderr)

with open(out_path, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["cohort", "sample", "total_gene_count", "n_genes_detected",
                "gene_size_factor", "method"])
    w.writerows(rows)

print(f"[factors] {len(rows)} samples across {len(by_cohort)} cohorts -> {out_path}",
      file=sys.stderr)
