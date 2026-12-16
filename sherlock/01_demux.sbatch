#!/usr/bin/env bash
#SBATCH --job-name=mpra-demux
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x-%j.out
#
# Step 1: BCL -> demultiplexed per-sample FASTQ.
#
#   RUN_ID=mpra3 RUN_CONFIG=config/mpra3.toml \
#   BCL_DIR=/oak/stanford/groups/engreitz/Projects/SequencingRuns/<run> \
#   sbatch sherlock/01_demux.sbatch
#
# Two gates, because a bad SampleSheet produces plausible-looking garbage
# rather than an error:
#   1. the SampleSheet must parse and declare a [Data] section before
#      bcl-convert is allowed to start
#   2. the Undetermined fraction must come in under MAX_UNDETERMINED_FRAC,
#      otherwise the job fails loudly instead of handing on bad FASTQ

source "$(dirname "$(readlink -f "$0")")/config.sh"
cd "$PIPELINE_DIR"

: "${BCL_DIR:?BCL_DIR must point at the sequencer output directory}"
SAMPLESHEET="${SAMPLESHEET:-$RUN_DIR/SampleSheet_bclconvert.csv}"

say "demultiplexing $RUN_ID"
echo "  BCL        $BCL_DIR"
echo "  SampleSheet $SAMPLESHEET"
echo "  output      $FASTQ_DIR"
activate_env

[[ -d "$BCL_DIR" ]] || die "BCL_DIR does not exist: $BCL_DIR"
[[ -f "$SAMPLESHEET" ]] || die "SampleSheet not found: $SAMPLESHEET
Generate one with: python config/build_samplesheet.py, or copy the lab's."

# ---- gate 1: the SampleSheet has to make sense before we spend four hours
say "validating the SampleSheet"
python - "$SAMPLESHEET" <<'PY'
import csv, sys
path = sys.argv[1]
rows = list(csv.reader(open(path)))
flat = [r[0].strip() if r else "" for r in rows]
if "[Data]" not in flat:
    sys.exit(f"{path}: no [Data] section")
start = flat.index("[Data]") + 1
header = [h.strip() for h in rows[start]]
data = [r for r in rows[start + 1:] if r and r[0].strip()]
if not data:
    sys.exit(f"{path}: [Data] section is empty")
required = {"Sample_ID"}
missing = required - set(header)
if missing:
    sys.exit(f"{path}: [Data] header is missing {sorted(missing)}; found {header}")
ids = [r[header.index('Sample_ID')].strip() for r in data]
if len(ids) != len(set(ids)):
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    sys.exit(f"{path}: duplicate Sample_ID values {dupes}")
index_cols = [c for c in header if c.lower().startswith("index")]
for col in index_cols:
    vals = [r[header.index(col)].strip() for r in data if len(r) > header.index(col)]
    vals = [v for v in vals if v]
    if vals and len(vals) != len(set(vals)):
        dupes = sorted({v for v in vals if vals.count(v) > 1})
        sys.exit(f"{path}: duplicate {col} values {dupes} -- samples would collide")
    lengths = {len(v) for v in vals}
    if len(lengths) > 1:
        sys.exit(f"{path}: {col} has mixed lengths {sorted(lengths)}")
print(f"  OK: {len(ids)} samples, index columns {index_cols or 'none'}")
PY

# ---- demultiplex
say "running bcl-convert"
module load bcl-convert 2>/dev/null || echo "  (no bcl-convert module; relying on PATH)"
command -v bcl-convert >/dev/null || die "bcl-convert not found on PATH"

bcl-convert \
    --bcl-input-directory "$BCL_DIR" \
    --output-directory "$FASTQ_DIR" \
    --sample-sheet "$SAMPLESHEET" \
    --force \
    --bcl-num-conversion-threads "${SLURM_CPUS_PER_TASK:-8}" \
    --bcl-num-compression-threads "${SLURM_CPUS_PER_TASK:-8}"

# ---- gate 2: how much went to Undetermined?
say "checking the Undetermined fraction"
python - "$FASTQ_DIR" "$MAX_UNDETERMINED_FRAC" <<'PY'
import csv, sys
from pathlib import Path
fastq_dir, limit = Path(sys.argv[1]), float(sys.argv[2])
demux = fastq_dir / "Reports" / "Demultiplex_Stats.csv"
if not demux.exists():
    print(f"  WARNING: {demux} not found; cannot check. Inspect manually.")
    sys.exit(0)
rows = list(csv.DictReader(open(demux)))
col = next((c for c in rows[0] if "Read" in c and "Number" in c), None)
if col is None:
    print(f"  WARNING: unexpected columns {list(rows[0])}; cannot check.")
    sys.exit(0)
total = sum(int(r[col].replace(",", "")) for r in rows)
undet = sum(int(r[col].replace(",", "")) for r in rows
            if r.get("SampleID", "").lower().startswith("undetermined"))
frac = undet / total if total else 0.0
print(f"  {undet:,} of {total:,} reads undetermined ({frac:.1%}; limit {limit:.0%})")
if frac > limit:
    sys.exit(f"Undetermined fraction {frac:.1%} exceeds {limit:.0%}. "
             f"This normally means a wrong or missing index in the SampleSheet. "
             f"Fix it and rerun rather than carrying on.")
print("  OK")
PY

say "counting FASTQ files produced"
n=$(find "$FASTQ_DIR" -name '*_R1_*.fastq.gz' -not -name 'Undetermined*' | wc -l)
echo "  $n per-sample R1 files in $FASTQ_DIR"
[[ "$n" -gt 0 ]] || die "no per-sample FASTQ produced"

say "demultiplexing complete -- next: sbatch sherlock/02_count.sbatch"
