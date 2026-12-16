#!/usr/bin/env bash
# Bring a run's small files down from Oak to this laptop.
#
#   scripts/pull.sh mpra3
#   scripts/pull.sh mpra3 --with-results     # also fetch figures and tables
#
# Pulls 03_bundle.zip (about 20 KB) and MANIFEST.json into runs/<run_id>/.
# FASTQ and counts stay on Oak; the bundle holds everything the notebooks
# need, so there is no reason to copy gigabytes.
#
# Set SHERLOCK_USER once in your shell profile to avoid typing it:
#   export SHERLOCK_USER=ashna7n

set -euo pipefail

RUN_ID="${1:?usage: pull.sh <run_id> [--with-results]}"
WITH_RESULTS="${2:-}"

USER_NAME="${SHERLOCK_USER:-${USER:-}}"
HOST="${SHERLOCK_HOST:-login.sherlock.stanford.edu}"
MPRA_ROOT="${MPRA_ROOT:-/oak/stanford/groups/engreitz/Users/$USER_NAME/MPRA}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$HERE/runs/$RUN_ID"
mkdir -p "$DEST"

REMOTE="$USER_NAME@$HOST:$MPRA_ROOT/$RUN_ID"

echo "pulling $RUN_ID"
echo "  from  $REMOTE"
echo "  to    $DEST"
echo
echo "You will be asked for your Stanford password and Duo once; rsync reuses"
echo "the connection for the rest of this script."
echo

# One SSH connection for every transfer below, so Duo is prompted once.
CTRL="$(mktemp -u "${TMPDIR:-/tmp}/mpra-ssh-%C")"
SSH_OPTS="-o ControlMaster=auto -o ControlPath=$CTRL -o ControlPersist=120"
# shellcheck disable=SC2064
trap "ssh -O exit -o ControlPath=$CTRL $USER_NAME@$HOST 2>/dev/null || true" EXIT

rsync -avh --progress -e "ssh $SSH_OPTS" \
    "$REMOTE/03_bundle.zip" "$REMOTE/MANIFEST.json" "$DEST/" || {
        echo
        echo "Nothing pulled. Check that the Sherlock job finished:"
        echo "    ssh $USER_NAME@$HOST 'ls -l $MPRA_ROOT/$RUN_ID'"
        exit 1
    }

if [[ "$WITH_RESULTS" == "--with-results" ]]; then
    echo
    echo "also pulling 04_results/ (figures and tables)"
    rsync -avh --progress -e "ssh $SSH_OPTS" \
        "$REMOTE/04_results/" "$DEST/results/"
fi

echo
echo "done:"
ls -lh "$DEST"
cat <<EOF

Open the QC notebook:
    marimo edit notebooks/01_qc_and_counts.py

It picks up runs/$RUN_ID/03_bundle.zip automatically.
EOF
