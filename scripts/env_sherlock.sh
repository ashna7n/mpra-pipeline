#!/usr/bin/env bash
# Set up the Sherlock environment, in the order that works.
#
#   source scripts/env_sherlock.sh
#
# Deliberately NOT conda, and deliberately NOT the Snakemake SLURM executor
# plugin. See the two notes below -- both are things that have already
# failed here once.
#
# Safe to source repeatedly, and safe to source into an interactive shell:
# it sets no shell options that would outlive it.

# No `set -e` or `set -u`. This file is sourced, so those options persist in
# your interactive shell afterwards -- and with `set -u` anything that later
# reads an unset variable (SLURM_JOBID in Sherlock's own prompt, for one)
# kills the shell with "unbound variable".

MPRA_VENV="${MPRA_VENV:-$HOME/.venvs/mpra}"
MPRA_PY_MODULE="${MPRA_PY_MODULE:-python/3.12.1}"

_have() { command -v "$1" >/dev/null 2>&1; }
_say()  { printf '  %s\n' "$*"; }

printf '\n== MPRA environment ==\n'

# ---- 1. modules ----------------------------------------------------------
if _have module || _have ml; then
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
        _say "python3 is $(python3 -V 2>&1 | cut -d' ' -f2), but Snakemake and"
        _say "the config loader (tomllib) need 3.11 or newer."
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
        _say "installing snakemake into the venv (first time only)"
        pip install --quiet --no-cache-dir --upgrade pip
        # Just snakemake. NOT snakemake-executor-plugin-slurm:
        #
        #   that plugin requires numpy>=2.4.5, every numpy from 2.3 onward
        #   ships cp312 wheels tagged manylinux_2_27 or newer, Sherlock's
        #   glibc is older than that, so pip falls back to the numpy source
        #   tarball -- and the system assembler rejects `endbr64`, so the
        #   build dies after several minutes of compiling.
        #
        # We do not need it. scripts/run_sherlock.sh submits one sbatch job
        # that runs snakemake with --cores, and the rules run as parallel
        # local processes inside it. For a workload that counts 148M reads
        # in under a minute, per-rule submission buys nothing.
        #
        # --only-binary on the heavy packages means that if something ever
        # does pull them in, pip says so immediately instead of compiling
        # for ten minutes and then failing.
        pip install --quiet --no-cache-dir \
            --only-binary numpy,pandas,scipy,pyarrow \
            "snakemake>=8" \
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

# Worth knowing, because it decides which binary wheels can be installed
# at all. Anything needing a newer glibc than this has to be compiled.
if _have ldd; then
    printf '  %-22s %s\n' "glibc" "$(ldd --version 2>/dev/null | head -1 | awk '{print $NF}')"
fi

# The pipeline's cluster half must import with nothing but the stdlib.
_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if PYTHONPATH="$_HERE" python3 -c 'import mpra.counting, mpra.aggregate, mpra.bundle' 2>/dev/null; then
    printf '  %-22s %s\n' "mpra (stdlib core)" "imports cleanly"
else
    printf '  %-22s %s\n' "mpra (stdlib core)" "IMPORT FAILED from $_HERE"
fi
unset _HERE

cat <<EOF

  Next:  bash scripts/inspect_run.sh <EXPERIMENT>
         bash scripts/run_sherlock.sh <EXPERIMENT> --dry-run

  If bcl-convert and bcl2fastq are both missing and you need to
  demultiplex, find the module with:  ml spider bcl-convert

EOF
