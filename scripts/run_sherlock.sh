#!/usr/bin/env bash
# Run the cluster half for one experiment.
#
#   bash scripts/run_sherlock.sh MPRA_4 --dry-run     # see the plan
#   bash scripts/run_sherlock.sh MPRA_4 qc            # stop at the QC gate
#   bash scripts/run_sherlock.sh MPRA_4               # everything, then publish
#   bash scripts/run_sherlock.sh MPRA_4 --local       # here, not via SLURM
#   bash scripts/run_sherlock.sh MPRA_4 --unlock      # after a killed run
#
# How this submits work, and why.
#
# One sbatch job runs Snakemake with --cores, and the rules run as parallel
# local processes inside it. The alternative -- Snakemake's SLURM executor
# submitting one SLURM job per rule -- needs
# snakemake-executor-plugin-slurm, which requires numpy>=2.4.5, which has
# no wheel for Sherlock's glibc and so tries to compile and fails.
#
# That turns out to be the better design here anyway: counting 148M reads
# across 13 libraries takes 43 seconds on four cores, so per-rule
# submission would spend more time queueing than working.
#
# Resources for that one job, overridable:
#   MPRA_CPUS=16  MPRA_MEM=32G  MPRA_TIME=04:00:00
# Demultiplexing from BCL is the long pole; give it more time if you do it.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if [ $# -lt 1 ]; then
    cat <<EOF
usage: run_sherlock.sh <EXPERIMENT> [target] [snakemake args...]

targets:  qc       count, then stop at the QC gate (do this first)
          counts   the merged count matrix
          bundle   the bundle, without publishing
          (none)   everything, then publish to Oak

flags:    --local     run in this shell instead of submitting
          --dry-run   show the plan, run nothing
          --unlock    recover from a killed run

Experiments found:
EOF
    PYTHONPATH="$HERE" python3 -m mpra.scaffold list || true
    exit 2
fi

EXPERIMENT="$1"; shift

# ---- locate the experiment ------------------------------------------------
EXPERIMENTS_ROOT="${MPRA_EXPERIMENTS:-${MPRA_ROOT:-/oak/stanford/groups/engreitz/Users/$USER/MPRA}/Experiments}"
EXP_DIR="$EXPERIMENTS_ROOT/$EXPERIMENT"
if [ ! -d "$EXP_DIR" ]; then
    if [ -d "$EXPERIMENT" ]; then
        EXP_DIR="$(cd "$EXPERIMENT" && pwd)"
    else
        echo "No experiment '$EXPERIMENT' under $EXPERIMENTS_ROOT" >&2
        echo >&2
        echo "Create it with:  PYTHONPATH=$HERE python3 -m mpra.scaffold init $EXPERIMENT" >&2
        exit 1
    fi
fi
CONFIG="$EXP_DIR/experiment.toml"
[ -f "$CONFIG" ] || { echo "missing $CONFIG" >&2; exit 1; }

# ---- scratch --------------------------------------------------------------
SCRATCH_BASE="${SCRATCH:-${MPRA_SCRATCH:-/tmp}}"
SCRATCH_ROOT="$SCRATCH_BASE/mpra/$EXPERIMENT"
mkdir -p "$SCRATCH_ROOT/work/logs"

# ---- target and flags -----------------------------------------------------
TARGET=""
EXTRA=()
LOCAL=0
DRYRUN=0
for arg in "$@"; do
    case "$arg" in
        qc|counts|bundle|all) TARGET="$arg" ;;
        --local) LOCAL=1 ;;
        --dry-run|-n) DRYRUN=1; EXTRA+=("$arg") ;;
        *) EXTRA+=("$arg") ;;
    esac
done

CPUS="${MPRA_CPUS:-16}"
MEM="${MPRA_MEM:-32G}"
TIME="${MPRA_TIME:-04:00:00}"
ACCOUNT="${MPRA_SLURM_ACCOUNT:-engreitz}"
PARTITION="${MPRA_SLURM_PARTITION:-engreitz}"

command -v snakemake >/dev/null 2>&1 || {
    echo "snakemake not found. Run:  source scripts/env_sherlock.sh" >&2
    exit 1
}

# Snakemake's working directory decides where .snakemake/ lives. Putting it
# in scratch keeps the checkout clean, keeps the lock off Oak, and means a
# killed run never leaves a stale lock in a shared directory.
SNAKE_ARGS=(
    --snakefile "$HERE/workflow/Snakefile"
    --directory "$SCRATCH_ROOT"
    --profile "$HERE/profiles/sherlock"
    --config
        experiment_dir="$EXP_DIR"
        experiment_config="$CONFIG"
        scratch_root="$SCRATCH_ROOT"
)
[ -n "$TARGET" ] && SNAKE_ARGS+=("$TARGET")
[ ${#EXTRA[@]} -gt 0 ] && SNAKE_ARGS+=("${EXTRA[@]}")

cat <<EOF

== $EXPERIMENT ==
  config   $CONFIG
  scratch  $SCRATCH_ROOT
  publish  $EXP_DIR/outputs
  target   ${TARGET:-all (count, QC gate, bundle, publish)}

EOF

# A dry run, an unlock, or --local: do it here. Submitting a job to print a
# plan you then have to go and read in a log file helps nobody.
if [ "$LOCAL" = "1" ] || [ "$DRYRUN" = "1" ] \
   || printf '%s\n' "${EXTRA[@]+"${EXTRA[@]}"}" | grep -qx -- "--unlock" \
   || ! command -v sbatch >/dev/null 2>&1; then
    if ! command -v sbatch >/dev/null 2>&1 && [ "$LOCAL" != "1" ]; then
        echo "note: no sbatch on PATH, running here"
    fi
    echo "running locally on ${MPRA_CORES:-$CPUS} cores"
    set -x
    exec snakemake "${SNAKE_ARGS[@]}" --cores "${MPRA_CORES:-$CPUS}"
fi

# ---- submit one job that runs the whole workflow --------------------------
LOG="$SCRATCH_ROOT/work/logs/snakemake-%j.out"
echo "submitting one job: $CPUS cores, $MEM, $TIME, partition $PARTITION"

JOB=$(sbatch --parsable \
    --job-name "mpra-$EXPERIMENT" \
    --account "$ACCOUNT" \
    --partition "$PARTITION" \
    --cpus-per-task "$CPUS" \
    --mem "$MEM" \
    --time "$TIME" \
    --output "$LOG" \
    --chdir "$HERE" \
    --wrap "snakemake $(printf '%q ' "${SNAKE_ARGS[@]}") --cores $CPUS")

cat <<EOF
submitted job $JOB

  watch     squeue -j $JOB
  log       ${LOG/\%j/$JOB}
  output    $EXP_DIR/outputs

When it finishes, open the notebooks on your Mac -- Oak is mounted, so the
bundle is already there.
EOF
