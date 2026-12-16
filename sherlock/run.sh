#!/usr/bin/env bash
# Submit the whole Sherlock side as one command.
#
#   ./sherlock/run.sh mpra3 config/mpra3.toml [BCL_DIR]
#
# With a BCL_DIR, submits demultiplexing and then counting, the second
# dependent on the first succeeding. Without one, submits counting only,
# which is what you want when the FASTQ already exist.
#
# Prints the job ids and the single command to run afterwards. Nothing else
# to remember.

set -euo pipefail

RUN_ID="${1:?usage: run.sh <run_id> <run_config> [bcl_dir]}"
RUN_CONFIG="${2:?usage: run.sh <run_id> <run_config> [bcl_dir]}"
BCL_DIR="${3:-}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export RUN_ID RUN_CONFIG

# shellcheck disable=SC1091
source "$HERE/config.sh"

common=(--parsable --partition "$SLURM_PARTITION"
        --export "ALL,RUN_ID=$RUN_ID,RUN_CONFIG=$RUN_CONFIG,BCL_DIR=$BCL_DIR"
        --chdir "$PIPELINE_DIR")

if [[ -n "$BCL_DIR" ]]; then
    demux_id=$(sbatch "${common[@]}" \
        --output "$LOG_DIR/demux-%j.out" "$HERE/01_demux.sbatch")
    echo "submitted demux       job $demux_id"
    count_id=$(sbatch "${common[@]}" --dependency "afterok:$demux_id" \
        --output "$LOG_DIR/count-%j.out" "$HERE/02_count.sbatch")
    echo "submitted count       job $count_id  (waits for $demux_id)"
else
    echo "no BCL_DIR given -- skipping demultiplexing, using $FASTQ_DIR"
    count_id=$(sbatch "${common[@]}" \
        --output "$LOG_DIR/count-%j.out" "$HERE/02_count.sbatch")
    echo "submitted count       job $count_id"
fi

cat <<EOF

Watch:    squeue -u \$USER
Logs:     $LOG_DIR
Output:   $BUNDLE

When it finishes, on your laptop:
    scripts/pull.sh $RUN_ID
EOF
