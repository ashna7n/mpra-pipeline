#!/usr/bin/env bash
# Shared settings for the Sherlock side of the pipeline.
#
# Sourced by every sbatch script. Edit the four values under SETTINGS; the
# rest is derived so a run folder always has the same shape.
#
# Oak layout, created by the scripts themselves:
#
#   $MPRA_ROOT/<run_id>/
#     01_fastq/        demultiplexed reads        (large, stays here)
#     02_counts/       per-library counts + stats (small)
#     03_bundle.zip    the only file you move
#     04_results/      activity, statistics, figures, report
#     logs/            SLURM output, one file per job
#     MANIFEST.json    copied out of the bundle for quick inspection

set -euo pipefail

# ----------------------------------------------------------- SETTINGS

# Where every run folder lives.
MPRA_ROOT="${MPRA_ROOT:-/oak/stanford/groups/engreitz/Users/ashna7n/MPRA}"

# Where this pipeline is checked out on Sherlock.
PIPELINE_DIR="${PIPELINE_DIR:-$HOME/mpra-pipeline}"

# Conda environment carrying python>=3.11, pandas, numpy, scipy, matplotlib.
# bcl-convert and fastqc are loaded separately as modules where available.
CONDA_ENV="${CONDA_ENV:-$HOME/engreitz_conda/EngreitzLab}"

# SLURM account/partition. Check `sh_part` on Sherlock for what you can use.
SLURM_PARTITION="${SLURM_PARTITION:-engreitz,owners,normal}"

# Fail the run if more than this fraction of reads land in Undetermined,
# which almost always means a wrong index in the SampleSheet.
MAX_UNDETERMINED_FRAC="${MAX_UNDETERMINED_FRAC:-0.20}"

# Warn if a library matches fewer than this fraction of its reads to the
# barcode whitelist. Observed on good MPRA-3 libraries: 0.97.
MIN_MATCH_RATE="${MIN_MATCH_RATE:-0.80}"

# --------------------------------------------------------- DERIVED

: "${RUN_ID:?RUN_ID must be set, e.g. RUN_ID=mpra3}"
: "${RUN_CONFIG:?RUN_CONFIG must be set, e.g. RUN_CONFIG=config/mpra3.toml}"

RUN_DIR="$MPRA_ROOT/$RUN_ID"
FASTQ_DIR="$RUN_DIR/01_fastq"
COUNTS_DIR="$RUN_DIR/02_counts"
BUNDLE="$RUN_DIR/03_bundle.zip"
RESULTS_DIR="$RUN_DIR/04_results"
LOG_DIR="$RUN_DIR/logs"
FASTQC_DIR="$RUN_DIR/04_results/fastqc"

mkdir -p "$FASTQ_DIR" "$COUNTS_DIR" "$RESULTS_DIR" "$LOG_DIR" "$FASTQC_DIR"

activate_env() {
    if [[ -d "$CONDA_ENV" ]]; then
        # shellcheck disable=SC1091
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "$CONDA_ENV"
    fi
    python - <<'PY'
import sys
if sys.version_info < (3, 11):
    sys.exit(f"Python {sys.version.split()[0]} is too old; the pipeline needs >= 3.11")
for mod in ("pandas", "numpy", "scipy", "matplotlib"):
    __import__(mod)
print(f"  python {sys.version.split()[0]} with pandas/numpy/scipy/matplotlib")
PY
}

say() { printf '\n== %s\n' "$*"; }
die() { printf '\nERROR: %s\n' "$*" >&2; exit 1; }
