#!/usr/bin/env bash
# Copy this repository from your Mac to Sherlock.
#
#   bash scripts/sync_to_sherlock.sh            # show what would change
#   bash scripts/sync_to_sherlock.sh --go       # actually copy
#
# A stopgap until the GitHub repo exists. Once it does, the normal route is
# `git push` here and `git pull` on Sherlock, and this script is redundant.
#
# Copies code only. Experiments, results, scratch, the virtualenv and the
# git directory are all excluded, so nothing on Oak that the pipeline
# produced can be clobbered by a sync.
#
# Set these once in ~/.zshrc to avoid typing them:
#   export SHERLOCK_USER=ashna7n
#   export MPRA_OAK_SCRIPTS=/oak/stanford/groups/engreitz/Users/$SHERLOCK_USER/MPRA/Main_Scripts

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
USER_NAME="${SHERLOCK_USER:-${USER:-}}"
HOST="${SHERLOCK_HOST:-login.sherlock.stanford.edu}"
DEST="${MPRA_OAK_SCRIPTS:-/oak/stanford/groups/engreitz/Users/$USER_NAME/MPRA/Main_Scripts}"

DRY="--dry-run"
GO=0
for arg in "$@"; do
    case "$arg" in
        --go|--apply) DRY=""; GO=1 ;;
        *) echo "unknown flag: $arg" >&2; exit 2 ;;
    esac
done

cat <<EOF

== sync to Sherlock ==
  from   $HERE
  to     $USER_NAME@$HOST:$DEST
  mode   $([ "$GO" = 1 ] && echo "COPYING" || echo "dry run -- nothing will change")

EOF

# --delete keeps the remote an exact mirror, so files removed here (the old
# sherlock/ scripts, WORKFLOW.md) also disappear there. The excludes below
# are what protect anything that only exists on the cluster.
rsync -avh --delete $DRY \
    --exclude '.git/' \
    --exclude '.snakemake/' \
    --exclude '__pycache__/' \
    --exclude '*.pyc' \
    --exclude '.DS_Store' \
    --exclude '.pixi/' \
    --exclude 'Experiments/' \
    --exclude 'runs/' \
    --exclude 'results/' \
    --exclude '_scratch_results/' \
    --exclude '.venv/' \
    "$HERE/" "$USER_NAME@$HOST:$DEST/"

if [ "$GO" = 0 ]; then
    cat <<EOF

Nothing was copied. Re-run with --go to do it:

    bash scripts/sync_to_sherlock.sh --go

EOF
else
    cat <<EOF

Done. On Sherlock:

    cd $DEST
    rm -rf ~/.venvs/mpra          # the old venv has no working snakemake
    source scripts/env_sherlock.sh

EOF
fi
