#!/usr/bin/env bash
# Look before you leap. Read-only recon of an experiment's input.
#
#   bash scripts/inspect_run.sh MPRA_4
#
# Answers the questions that decide the config, without running anything:
#   - does the run directory hold BCLs or FASTQ already?
#   - what is the real cycle structure, from RunInfo.xml?
#   - do the reference tables parse, and are the barcodes sane?
#   - would the poly-G filter discard a real barcode?
#
# Writes nothing except a copy of its own output into the experiment's
# outputs/qc/ folder. Never touches the sequencing run, and never touches
# inputs/.

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXPERIMENT="${1:?usage: inspect_run.sh <EXPERIMENT>}"

EXPERIMENTS_ROOT="${MPRA_EXPERIMENTS:-${MPRA_ROOT:-/oak/stanford/groups/engreitz/Users/$USER/MPRA}/Experiments}"
EXP_DIR="$EXPERIMENTS_ROOT/$EXPERIMENT"
[ -d "$EXP_DIR" ] || EXP_DIR="$EXPERIMENT"
CONFIG="$EXP_DIR/experiment.toml"
[ -f "$CONFIG" ] || { echo "missing $CONFIG" >&2; exit 1; }

OUT="$EXP_DIR/outputs/qc/run_inspection.txt"
mkdir -p "$(dirname "$OUT")"

PYTHONPATH="$HERE" python3 - "$CONFIG" "$EXP_DIR" <<'PY' | tee "$OUT"
import sys, glob, os
from pathlib import Path

sys.path.insert(0, os.environ.get("PYTHONPATH", "."))
from mpra import _toml, _tsv
from mpra.counting import polyg_safe, revcomp

cfg_path, exp_dir = Path(sys.argv[1]), Path(sys.argv[2])
cfg = _toml.load(cfg_path)
name = cfg.get("experiment") or cfg.get("run_id") or exp_dir.name
run = cfg.get("run", {})
counting = cfg.get("counting", {})

def head(t): print(f"\n{t}\n" + "-" * 72)

print(f"Inspection of {name}")
print("=" * 72)
print(f"config      {cfg_path}")
print(f"description {cfg.get('description') or '(none)'}")

# ---- 1. where are the reads ----------------------------------------------
head("1. input")
bcl = os.path.expandvars(str(run.get("bcl_dir", "") or ""))
fq = os.path.expandvars(str(run.get("fastq_dir", "") or ""))
if bcl:
    p = Path(bcl)
    print(f"run.bcl_dir   {bcl}")
    if not p.exists():
        print("  DOES NOT EXIST")
    else:
        bcls = list(p.rglob("*.bcl.bgzf")) or list(p.rglob("*.bcl.gz")) \
            or list(p.rglob("*.cbcl"))
        fastqs = list(p.rglob("*_R1_*.fastq.gz"))
        print(f"  {len(bcls)} base-call files, {len(fastqs)} FASTQ")
        info = p / "RunInfo.xml"
        if info.exists():
            import xml.etree.ElementTree as ET
            root = ET.parse(info).getroot()
            reads = [(r.get("Number"), r.get("NumCycles"), r.get("IsIndexedRead"))
                     for r in root.iter("Read")]
            lanes = root.find(".//FlowcellLayout")
            print("  RunInfo.xml reads: " + ", ".join(
                f"R{n}={c}{' (index)' if i == 'Y' else ''}" for n, c, i in reads))
            if lanes is not None:
                print(f"  lanes: {lanes.get('LaneCount')}")
            r1 = next((int(c) for n, c, i in reads if i != "Y"), None)
            need = int(counting.get("offset", 0)) + \
                int(counting.get("barcode_length", 8)) + \
                len(counting.get("anchor", "") or "")
            if r1 is not None and r1 < need:
                print(f"  WARNING: Read1 is {r1} cycles but the barcode plus "
                      f"anchor needs {need}")
        else:
            print("  no RunInfo.xml -- is this a run directory?")
        if fastqs and not bcls:
            print("  -> this looks like FASTQ, not BCL. Set run.fastq_dir "
                  "instead and clear run.bcl_dir.")
elif fq:
    print(f"run.fastq_dir {fq}")
    hits = sorted(glob.glob(os.path.join(fq, "**", "*_R1*.fastq.gz"),
                            recursive=True))
    hits = [h for h in hits if "Undetermined" not in os.path.basename(h)]
    print(f"  {len(hits)} per-sample Read1 files")
    for h in hits[:5]:
        print(f"    {os.path.basename(h)}  "
              f"{os.path.getsize(h) / 1e6:.0f} MB")
    if len(hits) > 5:
        print(f"    ... and {len(hits) - 5} more")
else:
    print("  NEITHER run.bcl_dir NOR run.fastq_dir is set -- nothing to do.")

# ---- 2. reference tables --------------------------------------------------
head("2. reference tables")
paths = cfg.get("paths", {})

def resolve(key, default):
    v = paths.get(key, default)
    p = Path(v)
    return p if p.is_absolute() else (exp_dir / p)

barcodes_path = resolve("barcodes", "inputs/barcodes.tsv")
samples_path = resolve("samples", "inputs/samples.tsv")

barcodes = []
try:
    barcodes = _tsv.read_rows(barcodes_path)
    seq_col = counting.get("seq_column", "barcode_seq")
    _tsv.require_columns(barcodes, ["barcode_id", seq_col], str(barcodes_path))
    seqs = [b[seq_col] for b in barcodes]
    lengths = sorted({len(s) for s in seqs})
    print(f"barcodes.tsv  {len(barcodes)} barcodes, length(s) {lengths}")
    if len(set(seqs)) != len(seqs):
        dup = sorted({s for s in seqs if seqs.count(s) > 1})
        print(f"  FATAL: duplicate sequences {dup[:5]}")
    # minimum pairwise Hamming distance decides whether 1-mismatch rescue
    # can ever be unambiguous
    if len(lengths) == 1 and len(seqs) <= 2000:
        worst = min((sum(a != b for a, b in zip(x, y))
                     for i, x in enumerate(seqs) for y in seqs[i + 1:]),
                    default=99)
        print(f"  minimum pairwise Hamming distance: {worst}")
        if worst < 3:
            print(f"  -> a single error can sit one substitution from two "
                  f"barcodes; those reads are discarded as ambiguous, not "
                  f"guessed")
    safety = polyg_safe(seqs, lengths[0] if lengths else 8,
                        float(counting.get("polyg_frac", 0.875)))
    verdict = "safe" if safety["safe"] else "UNSAFE"
    print(f"  poly-G filter: {verdict} -- most G-rich real barcode is "
          f"{safety['worst_barcode']} with {safety['max_g_in_a_real_barcode']} G, "
          f"threshold {safety['threshold_g']}")
except Exception as exc:
    print(f"barcodes.tsv  PROBLEM: {exc}")

try:
    samples = _tsv.read_rows(samples_path)
    _tsv.require_columns(samples, ["sample_id", "assay", "biorep", "techrep",
                                   "counts_file"], str(samples_path))
    _tsv.assert_unique(samples, "sample_id", str(samples_path))
    assays = {}
    for s in samples:
        assays[s["assay"]] = assays.get(s["assay"], 0) + 1
    print(f"samples.tsv   {len(samples)} libraries, {assays}")
    bioreps = sorted({s["biorep"] for s in samples})
    print(f"  bioreps {bioreps}")
    treatments = sorted({s.get("treatment", "") for s in samples})
    if any(treatments):
        print(f"  treatments {[t for t in treatments if t]}")
    # a DNA library with no RNA partner cannot give a ratio
    def key(s):
        return (s["biorep"], s.get("treatment", ""))
    dna = {key(s) for s in samples if s["assay"].upper() in ("DNA", "GDNA")}
    rna = {key(s) for s in samples if s["assay"].upper() == "RNA"}
    unpaired = (dna ^ rna)
    if unpaired:
        print(f"  WARNING: unpaired (biorep, treatment) groups: "
              f"{sorted(unpaired)} -- no DNA/RNA ratio is defined there")
except Exception as exc:
    print(f"samples.tsv   PROBLEM: {exc}")

# ---- 3. read structure ----------------------------------------------------
head("3. read structure")
anchor = counting.get("anchor", "") or ""
print(f"  barcode  {counting.get('barcode_length', 8)} bp at offset "
      f"{counting.get('offset', 0)}")
print(f"  anchor   {anchor or '(none)'}"
      + (f"   revcomp {revcomp(anchor)}" if anchor else ""))
print(f"  mode     {counting.get('mode', 'strict')}, "
      f"anchor_mode {counting.get('anchor_mode', 'position')}, "
      f"orientation {counting.get('orientation', 'auto')}")
if barcodes and anchor:
    seq_col = counting.get("seq_column", "barcode_seq")
    inside = [b["barcode_id"] for b in barcodes
              if anchor[:4] in b[seq_col]][:5]
    if inside:
        print(f"  note: the anchor's first 4 bases appear inside "
              f"barcode(s) {inside} -- the anchor search starts at the "
              f"designed position precisely so these are not lost")
print("  orientation is probed per library and reported in qc_summary.tsv;")
print("  a flipped library shows up as a number, not as empty counts.")

print("\n" + "=" * 72)
print("If the above looks right:  bash scripts/run_sherlock.sh "
      f"{name} --dry-run")
PY

echo
echo "saved to $OUT"
