"""Stage 1b -- per-library counts into one matrix, plus the QC gate.

STDLIB ONLY. Runs on the cluster. No pandas, no numpy, no plots.

Two outputs:

  counts_barcode.tsv   barcodes x libraries, raw counts
  qc_summary.tsv       one row per library: depth, extraction rate,
                       orientation, poly-G fraction, barcodes detected

and a plain-text report stating whether each QC threshold was met. The
thresholds are a gate, not a formality: an orientation flip or a dead
anchor returns zeros rather than an error, so the run has to be stopped
here rather than discovered three figures later.
"""

from __future__ import annotations

import json
from pathlib import Path

from . import _tsv

# Defaults chosen from observed good runs: MPRA-3 libraries extract 97-98%
# of reads and detect every designed barcode in gDNA.
DEFAULT_GATES = {
    "min_frac_barcode_extracted": 0.80,
    "min_match_rate": 0.80,
    "max_frac_polyg_of_extracted": 0.05,
    "min_frac_barcodes_detected": 0.90,
    "min_total_reads": 100_000,
}


def load_library(counts_dir: Path, counts_file: str) -> tuple[dict, dict, dict]:
    """Read one library's counts, read stats and quality summary."""
    path = Path(counts_dir) / counts_file
    counts = {r["barcode_id"]: _tsv.to_int(r["count"])
              for r in _tsv.read_rows(path)}

    from .counting import counts_stem
    stem = counts_stem(path.name)

    stats: dict[str, int] = {}
    stats_path = path.parent / f"{stem}.stats.tsv"
    if stats_path.exists():
        for line in stats_path.read_text().splitlines():
            key, _, value = line.partition("\t")
            if value.strip().lstrip("-").isdigit():
                stats[key] = int(value)

    quality: dict = {}
    qc_path = path.parent / f"{stem}.readqc.json"
    if qc_path.exists():
        quality = json.loads(qc_path.read_text())
    return counts, stats, quality


def build(counts_dir: str | Path, samples: list[dict], barcodes: list[dict],
          out_dir: str | Path, gates: dict | None = None) -> dict:
    """Merge per-library counts and evaluate the QC gate."""
    counts_dir = Path(counts_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    gates = {**DEFAULT_GATES, **(gates or {})}

    barcode_ids = [b["barcode_id"] for b in barcodes]
    designed = len(barcode_ids)

    matrix: dict[str, dict[str, int]] = {}
    qc_rows: list[dict] = []
    missing: list[str] = []

    for s in samples:
        sample_id = s["sample_id"]
        try:
            counts, stats, quality = load_library(counts_dir, s["counts_file"])
        except FileNotFoundError:
            missing.append(sample_id)
            continue
        matrix[sample_id] = counts

        total = stats.get("total_reads", 0) or 0
        extracted = stats.get("reads_extracted", total)
        matched = (stats.get("reads_matched_exact", 0)
                   + stats.get("reads_matched_1mm", 0))
        detected = sum(1 for b in barcode_ids if counts.get(b, 0) > 0)
        denom_total = total or 1
        denom_extracted = extracted or 1

        qc_rows.append({
            "sample_id": sample_id,
            "assay": s.get("assay", ""),
            "biorep": s.get("biorep", ""),
            "techrep": s.get("techrep", ""),
            "treatment": s.get("treatment", ""),
            "total_reads": total,
            "reads_extracted": extracted,
            "frac_barcode_extracted": round(extracted / denom_total, 5),
            "reads_matched": matched,
            "match_rate": round(matched / denom_total, 5),
            "reads_ambiguous_1mm": stats.get("reads_ambiguous_1mm", 0),
            "reads_unmatched": stats.get("reads_unmatched", 0),
            "reads_polyg": stats.get("reads_polyg", 0),
            "frac_polyg_of_extracted": round(
                stats.get("reads_polyg", 0) / denom_extracted, 5),
            "reads_anchor_missing": stats.get("reads_anchor_missing", 0),
            "barcodes_detected": detected,
            "barcodes_designed": designed,
            "frac_barcodes_detected": round(detected / (designed or 1), 5),
            "orientation_used": quality.get("orientation_used", ""),
            "frac_hit_fwd": quality.get("frac_hit_fwd", ""),
            "frac_hit_rc": quality.get("frac_hit_rc", ""),
            "mean_quality": quality.get("mean_quality", ""),
            "mean_quality_barcode_region":
                quality.get("mean_quality_barcode_region", ""),
        })

    if missing:
        raise FileNotFoundError(
            f"counts missing for {len(missing)} librar"
            f"{'y' if len(missing) == 1 else 'ies'}: {missing}")

    _tsv.write_matrix(out_dir / "counts_barcode.tsv", "barcode_id",
                      barcode_ids, [s["sample_id"] for s in samples], matrix)
    _tsv.write_rows(out_dir / "qc_summary.tsv", qc_rows)

    verdict = evaluate(qc_rows, gates)
    (out_dir / "qc_report.txt").write_text(render_report(qc_rows, verdict, gates))
    return {"qc_rows": qc_rows, "verdict": verdict,
            "counts_path": str(out_dir / "counts_barcode.tsv"),
            "qc_path": str(out_dir / "qc_summary.tsv"),
            "report_path": str(out_dir / "qc_report.txt")}


def evaluate(qc_rows: list[dict], gates: dict) -> dict:
    """Which libraries fail which threshold."""
    checks = [
        ("frac_barcode_extracted", "min", gates["min_frac_barcode_extracted"],
         "reads from which a barcode could be extracted"),
        ("match_rate", "min", gates["min_match_rate"],
         "reads matching a designed barcode"),
        ("frac_polyg_of_extracted", "max", gates["max_frac_polyg_of_extracted"],
         "extracted k-mers that were poly-G (NextSeq dark cycles)"),
        ("frac_barcodes_detected", "min", gates["min_frac_barcodes_detected"],
         "designed barcodes seen at least once"),
        ("total_reads", "min", gates["min_total_reads"], "reads in the library"),
    ]
    failures: list[dict] = []
    for row in qc_rows:
        for field, direction, threshold, label in checks:
            value = row.get(field)
            if value in ("", None):
                continue
            bad = value < threshold if direction == "min" else value > threshold
            if bad:
                failures.append({"sample_id": row["sample_id"], "check": field,
                                 "value": value, "threshold": threshold,
                                 "direction": direction, "label": label})

    orientations = {r["orientation_used"] for r in qc_rows if r["orientation_used"]}
    mixed = len(orientations) > 1
    return {"failures": failures, "passed": not failures and not mixed,
            "orientations": sorted(orientations), "mixed_orientation": mixed}


def render_report(qc_rows: list[dict], verdict: dict, gates: dict) -> str:
    """A plain-text report. No plots -- those belong in the notebook."""
    width = max((len(r["sample_id"]) for r in qc_rows), default=10) + 2
    lines = [
        "MPRA counting QC report",
        "=" * 72,
        "",
        f"{len(qc_rows)} libraries, "
        f"{sum(r['total_reads'] for r in qc_rows):,} reads total",
        "",
        f"{'library':<{width}}{'reads':>14}{'extracted':>11}{'matched':>9}"
        f"{'polyG':>8}{'bc seen':>9}{'orient':>8}{'meanQ':>7}",
        "-" * 72,
    ]
    for r in sorted(qc_rows, key=lambda r: r["sample_id"]):
        lines.append(
            f"{r['sample_id']:<{width}}{r['total_reads']:>14,}"
            f"{r['frac_barcode_extracted']:>11.1%}{r['match_rate']:>9.1%}"
            f"{r['frac_polyg_of_extracted']:>8.2%}"
            f"{r['barcodes_detected']:>5}/{r['barcodes_designed']:<3}"
            f"{str(r['orientation_used']):>8}"
            f"{(r['mean_quality'] if r['mean_quality'] != '' else 0):>7.1f}")

    lines += ["", "Thresholds", "-" * 72]
    for key, value in sorted(gates.items()):
        lines.append(f"  {key:<34} {value}")

    lines += ["", "Verdict", "-" * 72]
    if verdict["mixed_orientation"]:
        lines.append(
            f"  FAIL  libraries disagree on barcode orientation: "
            f"{verdict['orientations']}. One set of libraries is reading the "
            f"opposite strand; counts are not comparable across them.")
    if verdict["failures"]:
        for f in verdict["failures"]:
            arrow = "below" if f["direction"] == "min" else "above"
            lines.append(
                f"  FAIL  {f['sample_id']}: {f['check']} = {f['value']} is "
                f"{arrow} {f['threshold']}  ({f['label']})")
    if verdict["passed"]:
        lines.append("  PASS  every library cleared every threshold.")
    else:
        lines += [
            "",
            "  Counting that returns zeros does not raise an error, so these",
            "  thresholds are the only thing standing between a failed",
            "  extraction and a plausible-looking figure. Diagnose before",
            "  continuing.",
        ]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    """`python -m mpra.aggregate` -- merge counts and run the QC gate."""
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--counts-dir", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--barcodes", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--fail-on-gate", action="store_true",
                    help="exit non-zero if any threshold is missed")
    args = ap.parse_args(argv)

    samples = _tsv.read_rows(args.samples)
    _tsv.require_columns(samples, ["sample_id", "counts_file"], args.samples)
    _tsv.assert_unique(samples, "sample_id", args.samples)
    barcodes = _tsv.read_rows(args.barcodes)
    _tsv.require_columns(barcodes, ["barcode_id"], args.barcodes)

    out = build(args.counts_dir, samples, barcodes, args.out_dir)
    print(Path(out["report_path"]).read_text())
    if args.fail_on_gate and not out["verdict"]["passed"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
