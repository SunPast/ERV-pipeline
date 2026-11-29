#!/usr/bin/env bash
# One entry point that is safe on a fresh checkout:
#   preflight -> unlock a stale directory -> run until `all` is complete.
#
#   ./run.sh                       # config/config.yaml, config/samples.tsv
#   CORES=32 ./run.sh              # limit cores
#   SAMPLES=config/my.tsv ./run.sh # different sample sheet
#   CONFIG=config/config.yaml SHM_GB=450 ./run.sh
#
# Every finished sample is skipped, so re-running after an interruption resumes.
set -euo pipefail
cd "$(dirname "$0")"

CONFIG=${CONFIG:-config/config.yaml}
SAMPLES=${SAMPLES:-}
CORES=${CORES:-32}
SHM_GB=${SHM_GB:-450}
HDD_GB=${HDD_GB:-300}
HDD2_GB=${HDD2_GB:-300}

PY=${PY:-.venv/bin/python}
if [ ! -x "$PY" ]; then PY=python3; fi
SM=${SM:-.venv/bin/snakemake}
if [ ! -x "$SM" ]; then SM=snakemake; fi

echo "==> preflight"
"$PY" workflow/scripts/preflight.py --config "$CONFIG" \
    ${SAMPLES:+--samples "$SAMPLES"}

SM_ARGS=(--configfile "$CONFIG")
if [ -n "$SAMPLES" ]; then SM_ARGS+=(--config samples="$SAMPLES"); fi

echo "==> unlock (no-op when the directory is not locked)"
"$SM" "${SM_ARGS[@]}" --unlock >/dev/null 2>&1 || true

echo "==> run"
exec env -u LD_LIBRARY_PATH "$SM" "${SM_ARGS[@]}" \
    -p --cores "$CORES" \
    --resources "shm_gb=$SHM_GB hdd_gb=$HDD_GB hdd2_gb=$HDD2_GB" \
    --keep-going --rerun-incomplete --latency-wait 60 \
    -- all
