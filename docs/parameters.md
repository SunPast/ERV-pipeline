# Parameter reference

## Global

| Parameter | Default | Description |
|---|---|---|
| `genome` | hg38 | Must match the BAM; do not mix with hg19 |
| `annotation_release` | GENCODE_v34 | Must match the annotation used when aligning the BAM |
| `filter.min_count` | 2 | Applies to `erv_subfamily_evidence.tsv` only (a subfamily counts as supported by a tool at >=2 counts in any sample). Per-sample counts and `standard/` keep their raw values |
| `normalization.erv` | median_ratio_all_positive | Gene-derived per-cohort size factors; Python DESeq2-style median-of-ratios over all-positive genes, not an exact DESeq2 call |

## Strandedness

Every cohort here was sequenced unstranded, which is what the rules encode:
`TEcount` runs without `--stranded` (tool default `no`) and `featureCounts`
runs without `-s` (default `0`). Neither is a config key; a stranded (dUTP)
library needs `--stranded reverse` in `workflow/rules/tetranscripts.smk` and
`-s 2` in `workflow/rules/gene_counts.smk`, and then a requantification of that
cohort — changing a command changes the Snakemake fingerprint, so those jobs
rerun. STAR's multi-mapping caps are likewise left at their defaults (10 / 50);
for a TE-focused run add `--outFilterMultimapNmax 100 --outAnchorMultimapNmax
100` through `tools.star.extra` and record it.

## TEtranscripts

| Parameter | Value | Description |
|---|---|---|
| `--mode` | multi | Multi-mapping reads are distributed by EM; `uniq` substantially underestimates |
| `--GTF` | GENCODE v34 | Gene annotation |
| `--TE` | unified locus GTF | One gene per rmsk fragment, which gives locus level |
| `level` | locus + subfamily | Subfamily is aggregated from locus, no separate run needed |
| Counting backend | `TEcount` | Single-sample counting; `TEtranscripts` requires pairs (-t/-c) and does not fit a per-sample workflow |
| TE GTF | `te_locus.exon.gtf` | Must contain only exon lines and must include `family_id`/`class_id` |

Note: locus-level and subfamily-level values **are not exactly equal** (multi-mapping is distributed more finely); the difference must be noted in the report.

## Telescope

| Parameter | Value | Description |
|---|---|---|
| `--attribute` | `gene_id` | Not passed: the default is `locus`, and the `locus` attribute of the unified GTF equals `gene_id`, so results are identical either way (observed `assign.log`: `attribute: locus`) |
| `--max_iter` | 200 | Consistent with the 2019 paper |
| `--theta_prior` | 200000 | Default value, also used by the old full rerun |
| `--ncpu` | **1** | Must be 1: >1 uses the parallel loader, which calls `fetch(region)` on the BAM and needs an index; collated BAMs cannot be indexed (`Chromosome blocks not continuous`). Parallelism comes from "concurrent samples", not multi-threading within one sample |
| `--reassign_mode` | default exclude | Consistent with the old full rerun, for easy comparison |

Prerequisite: the BAM must be `samtools collate`d (same read pair adjacent), otherwise assign fails.
In samtools 1.18, `-n` means "number of temporary files", not "sort by name".

## SQuIRE

| Parameter | Value | Description |
|---|---|---|
| `--read_length` | 36 | Consistent with historical runs; must be changed for other data. It only scales SQuIRE's own gene counts (`coverage*length/read_length`), not the TE counts this pipeline uses |
| `Count --em` | auto | Consistent with historical runs |
| `clean_folder` | `{outdir}/annotation/squire_clean` | Built by `annotation.smk` from the full-TE GTF (all TE classes, ERV part on canonical coordinates), not SQuIRE's native Build output |

## Keys that no rule reads

These entries exist for documentation or for external consumers and are **not**
read by any rule, so editing them changes nothing (verified by grep in
`workflow/`): `paths.te_gtf_locus`, `paths.te_exon_gtf` (the annotation is
rebuilt from `te_gtf_official` by `annotation.smk`), `paths.ervmap_bed`,
`paths.squire_clean`, `paths.squire_clean_full`, `filter.min_norm_count`,
`normalization.*`, `normalization.tpm_decimals`, `resources.max_concurrent_*`,
`tools.tetranscripts.te_gtf`, `tools.telescope.te_gtf`, and
`tools.ervmap.run` (that layer is an import driven by the presence of
`ervmap_raw/<cohort>/<sample>ERVresults.txt`).

## Resources

| Parameter | Value | Basis |
|---|---|---|
| `max_concurrent_telescope` | 24 | Back-calculated from measured `/dev/shm` and memory usage; median single-sample output 6.7 GB |
| `telescope_mem_mb` | 120000 | 720k-locus pilot measured about 4.8 GB/sample, about 120 GB at 24 concurrent |
| `max_concurrent_squire` | 6 | 10 threads × 6 = 60, within the single-machine limit |
