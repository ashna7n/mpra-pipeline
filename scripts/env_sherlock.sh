#!/usr/bin/env bash
# Set up the Sherlock environment, in the order that works.
#
#   source scripts/env_sherlock.sh
#
# Deliberately NOT conda. The pipeline's cluster half is stdlib-only, so
# all it needs is a Python 3.11+ interpreter and Snakemake. Conda on a
# login node is slow at best, and `--use-conda` without a conda binary on
# PATH is a hard error -- which is how this bit the lab last time.
#
# What this does:
#   1. loads Lmod modules for python and the demultiplexer
#   2. creates ~/.venvs/mpra on first use and installs snakemake into it
#   3. reports what is and is not available, rather than failing later
#
# Safe to source repeatedly.

# Not `set -e`: this file is sourced, and killing the user's shell on a
# missing optional module would be rude.
set -uo pipefail

MPRA_VENV="${MPRA_VENV:-$HOME/.venvs/mpra}"
MPRA_PY_MODULE="${MPRA_PY_MODULE:-python/3.12.1}"

_have() { command -v "$1" >/dev/null 2>&1; }
_say()  { printf '  %s\n' "$*"; }

printf '\n== MPRA environment ==\n'

# ---- 1. modules ----------------------------------------------------------
if _have module || _have ml; then
    # Python first: everything else is layered on it.
    module load "$MPRA_PY_MODULE" 2>/dev/null \
        || module load python/3.12 2>/dev/null \
        || module load python/3.11 2>/dev/null \
        || _say "no python module loaded; using whatever is on PATH"

    # Demultiplexing. Only needed when run.bcl_dir is set.
    module load bcl-convert 2>/dev/null \
        || module load bcl2fastq 2>/dev/null \
        || true
else
    _say "Lmod not found -- not on Sherlock? Using PATH as-is."
fi

# ---- 2. python ------------------------------------------------------------
PY_OK=0
if _have python3; then
    if python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3,11) else 1)'; then
        PY_OK=1
    else
        _say "python3 is $(python3 -V 2>&1 | cut -d' ' -f2), but Snakemake 8"
        _say "and the config loader (tomllib) need 3.11 or newer."
        _say "Try: ml spider python   and set MPRA_PY_MODULE accordingly."
    fi
else
    _say "no python3 on PATH"
fi

# ---- 3. venv --------------------------------------------------------------
if [ "$PY_OK" = "1" ]; then
    if [ ! -d "$MPRA_VENV" ]; then
        _say "creating $MPRA_VENV (first time only)"
        python3 -m venv "$MPRA_VENV" || _say "venv creation failed"
    fi
    # shellcheck disable=SC1091
    [ -f "$MPRA_VENV/bin/activate" ] && source "$MPRA_VENV/bin/activate"

    if ! _have snakemake; then
        _say "installing snakemake into the venv"
        # --no-cache-dir keeps $HOME quota down; these are pure-Python
        # wheels, so nothing gets compiled here.
        pip install --quiet --no-cache-dir --upgrade pip
        pip install --quiet --no-cache-dir \
            "snakemake>=8" snakemake-executor-plugin-slurm \
            || _say "snakemake install failed -- see the output above"
    fi
fi

# ---- 4. report ------------------------------------------------------------
printf '\n  %-22s %s\n' "python" "$(python3 -V 2>&1 || echo 'MISSING')"
printf '  %-22s %s\n' "venv" "${VIRTUAL_ENV:-none}"
printf '  %-22s %s\n' "snakemake" "$(snakemake --version 2>/dev/null || echo 'MISSING')"
for tool in bcl-convert bcl2fastq rsync sbatch; do
    if _have "$tool"; then
        printf '  %-22s %s\n' "$tool" "$(command -v "$tool")"
    else
        printf '  %-22s %s\n' "$tool" "not found"
    fi
done

# The pipeline's cluster half must import with nothing but the stdlib.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if PYTHONPATH="$HERE" python3 -c 'import mpra.counting, mpra.aggregate, mpra.bundle' 2>/dev/null; then
    printf '  %-22s %s\n' "mpra (stdlib core)" "imports cleanly"
else
    printf '  %-22s %s\n' "mpra (stdlib core)" "IMPORT FAILED from $HERE"
fi

cat <<EOF

  Next:  bash scripts/inspect_run.sh <EXPERIMENT>
         bash scripts/run_sherlock.sh <EXPERIMENT> --dry-run

  If bcl-convert and bcl2fastq are both missing and you need to
  demultiplex, find the module with:  ml spider bcl-convert

EOF
