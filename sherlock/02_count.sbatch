#!/usr/bin/env bash
#SBATCH --job-name=mpra-count
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=%x-%j.out
#
# Step 2: FASTQ -> counts -> bundle, plus archived FastQC reports.
#
#   RUN_ID=mpra3 RUN_CONFIG=config/mpra3.toml sbatch sherlock/02_count.sbatch
#
# Produces $RUN_DIR/03_bundle.zip, which is the only file you need to move.
# Counting is parallel across libraries, one core each: ~148M reads in about
# 80 seconds on 4 cores, proportionally faster on 16.

source "$(dirname "$(readlink -f "$0")")/config.sh"
cd "$PIPELINE_DIR"

say "counting barcodes for $RUN_ID"
echo "  config   $RUN_CONFIG"
echo "  fastq    $FASTQ_DIR"
echo "  counts   $COUNTS_DIR"
echo "  bundle   $BUNDLE"
activate_env

[[ -f "$RUN_CONFIG" ]] || die "run config not found: $RUN_CONFIG (relative to $PIPELINE_DIR)"
n_fastq=$(find "$FASTQ_DIR" -name '*_R1_*.fastq.gz' -not -name 'Undetermined*' | wc -l)
[[ "$n_fastq" -gt 0 ]] || die "no FASTQ in $FASTQ_DIR -- run 01_demux.sbatch first"
echo "  $n_fastq FASTQ files to process"

# ---- FastQC, archived on Oak for anyone who asks for the standard report
if command -v fastqc >/dev/null || module load fastqc 2>/dev/null; then
    say "FastQC"
    find "$FASTQ_DIR" -name '*_R1_*.fastq.gz' -not -name 'Undetermined*' -print0 \
        | xargs -0 fastqc --quiet --outdir "$FASTQC_DIR" \
                          --threads "${SLURM_CPUS_PER_TASK:-4}"
    if command -v multiqc >/dev/null; then
        multiqc --quiet --force --outdir "$FASTQC_DIR" "$FASTQC_DIR"
    fi
    echo "  reports in $FASTQC_DIR"
else
    echo "  (fastqc unavailable; the notebook's sampled quality metrics still apply)"
fi

# ---- count, then bundle
say "counting"
python main.py --config "$RUN_CONFIG" --steps count,bundle \
    --workers "${SLURM_CPUS_PER_TASK:-4}" \
    --bundle-out "$BUNDLE" \
    --note "${NOTE:-counted on $(hostname) job ${SLURM_JOB_ID:-none}}"

# ---- gate: did every library match a sane fraction of its reads?
say "checking match rates"
python - "$COUNTS_DIR" "$MIN_MATCH_RATE" <<'PY'
import sys
from pathlib import Path
counts_dir, limit = Path(sys.argv[1]), float(sys.argv[2])
bad = []
files = sorted(counts_dir.glob("*.stats.tsv"))
if not files:
    sys.exit("no .stats.tsv files written -- counting did not run")
for f in files:
    stats = {}
    for line in f.read_text().splitlines():
        k, _, v = line.partition("\t")
        if v.strip().isdigit():
            stats[k] = int(v)
    total = stats.get("total_reads", 0)
    matched = stats.get("reads_matched_exact", 0) + stats.get("reads_matched_1mm", 0)
    rate = matched / total if total else 0.0
    flag = "  <-- LOW" if rate < limit else ""
    print(f"  {f.name.replace('.stats.tsv',''):<22} {total:>12,} reads  "
          f"{rate:6.1%} matched{flag}")
    if rate < limit:
        bad.append((f.name, rate))
if bad:
    sys.exit(f"{len(bad)} library/libraries below the {limit:.0%} match-rate "
             f"floor: {[b[0] for b in bad]}. Check the barcode whitelist and "
             f"the counting mode before using these counts.")
print("  all libraries above the floor")
PY

# ---- copy the manifest out of the bundle for quick inspection on Oak
python - "$BUNDLE" "$RUN_DIR/MANIFEST.json" <<'PY'
import json, shutil, sys, zipfile
src, dst = sys.argv[1], sys.argv[2]
with zipfile.ZipFile(src) as z:
    open(dst, "wb").write(z.read("manifest.json"))
print(f"  manifest copied to {dst}")
PY

say "done"
ls -lh "$BUNDLE"
cat <<EOF

Next, on your laptop:

    scripts/pull.sh $RUN_ID

then open notebooks/01_qc_and_counts.py.
EOF
