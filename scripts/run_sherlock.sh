#!/usr/bin/env bash
# Run the cluster half for one experiment.
#
#   bash scripts/run_sherlock.sh MPRA_4 --dry-run     # see the plan
#   bash scripts/run_sherlock.sh MPRA_4 qc            # stop at the QC gate
#   bash scripts/run_sherlock.sh MPRA_4               # everything, then publish
#   bash scripts/run_sherlock.sh MPRA_4 --local       # here, not via SLURM
#   bash scripts/run_sherlock.sh MPRA_4 --unlock      # after a killed run
#
# Resolves $SCRATCH at runtime and passes it in, so the experiment config
# holds no user-specific paths and works unchanged for anyone in the group.
#
# Everything after the experiment name is handed to Snakemake, except the
# two shorthands --local and the bare target names (qc, counts, bundle).

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if [ $# -lt 1 ]; then
    cat <<EOF
usage: run_sherlock.sh <EXPERIMENT> [target] [snakemake args...]

targets:  qc       count, then stop at the QC gate (do this first)
          counts   the merged count matrix
          bundle   the bundle, without publishing
          (none)   everything, then publish to Oak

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
    # also accept a path given directly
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
for arg in "$@"; do
    case "$arg" in
        qc|counts|bundle|all) TARGET="$arg" ;;
        --local) LOCAL=1 ;;
        *) EXTRA+=("$arg") ;;
    esac
done

PROFILE_ARGS=(--profile "$HERE/profiles/sherlock")
if [ "$LOCAL" = "1" ] || ! command -v sbatch >/dev/null 2>&1; then
    [ "$LOCAL" = "1" ] || echo "note: no sbatch on PATH, running locally"
    PROFILE_ARGS=(--cores "${MPRA_CORES:-4}")
fi

command -v snakemake >/dev/null 2>&1 || {
    echo "snakemake not found. Run:  source scripts/env_sherlock.sh" >&2
    exit 1
}

cat <<EOF

== $EXPERIMENT ==
  config   $CONFIG
  scratch  $SCRATCH_ROOT
  publish  $EXP_DIR/outputs
  target   ${TARGET:-all (count, QC gate, bundle, publish)}

EOF

# Snakemake's working directory decides where .snakemake/ (locks, metadata,
# the DAG cache) lives. Putting it in scratch rather than the repo keeps
# the checkout clean, keeps the lock off Oak, and means a killed run never
# leaves a stale lock in a directory other people share.
set -x
exec snakemake \
    --snakefile "$HERE/workflow/Snakefile" \
    --directory "$SCRATCH_ROOT" \
    "${PROFILE_ARGS[@]}" \
    --config experiment_dir="$EXP_DIR" \
             experiment_config="$CONFIG" \
             scratch_root="$SCRATCH_ROOT" \
    ${TARGET:+"$TARGET"} \
    ${EXTRA[@]+"${EXTRA[@]}"}
