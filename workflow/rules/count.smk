# ---------------------------------------------------------------------------
#  FASTQ -> counts -> QC gate -> bundle.
#
#  One counting job per library, so each gets its own log, its own retry,
#  and its own core. Measured: 148M reads across 13 libraries in 80 seconds
#  on 4 cores, so this is minutes, not hours.
#
#  Nothing here imports pandas or numpy, and nothing draws a figure.
# ---------------------------------------------------------------------------


rule count:
    """Count barcodes in one library's Read1."""
    input:
        fastq = lambda w: fastq_for(w.sample),
        barcodes = BARCODES,
    output:
        counts = os.path.join(COUNT_DIR, "{sample}.counts.tsv"),
        stats = os.path.join(COUNT_DIR, "{sample}.stats.tsv"),
        readqc = os.path.join(COUNT_DIR, "{sample}.readqc.json"),
    params:
        flags = counting_flags(),
        py = PY,
    log:
        os.path.join(LOGS, "count_{sample}.log")
    resources:
        mem_mb = 4000, runtime = 60
    threads: 1
    shell:
        r"""
        mkdir -p $(dirname {log}); exec > >(tee {log}) 2>&1
        mkdir -p $(dirname {output.counts})
        {params.py} -m mpra.counting \
            --fastq {input.fastq} \
            --barcodes {input.barcodes} \
            --output {output.counts} \
            --sample-id {wildcards.sample} \
            {params.flags}
        """


rule aggregate:
    """Merge the per-library counts and apply the QC gate.

    The gate is the point of this rule. Counting that extracts nothing does
    not raise -- it returns zeros, which look like a biological result. The
    thresholds in [gates] are the only thing standing between a failed
    extraction and a plausible figure, so a failure here stops the run.
    """
    input:
        counts = expand(os.path.join(COUNT_DIR, "{sample}.counts.tsv"),
                        sample=SAMPLES),
        samples = SAMPLES_TSV,
        barcodes = BARCODES,
    output:
        matrix = os.path.join(RESULTS, "counts_barcode.tsv"),
        qc = os.path.join(RESULTS, "qc_summary.tsv"),
        report = os.path.join(RESULTS, "qc_report.txt"),
    params:
        counts_dir = COUNT_DIR,
        out_dir = RESULTS,
        gates = GATES,
    log:
        os.path.join(LOGS, "aggregate.log")
    resources:
        mem_mb = 8000, runtime = 30
    run:
        import sys as _sys

        _sys.path.insert(0, str(PIPELINE_DIR))
        from mpra import _tsv as _t
        from mpra import aggregate as _agg

        Path(str(log)).parent.mkdir(parents=True, exist_ok=True)
        result = _agg.build(
            params.counts_dir,
            _t.read_rows(input.samples),
            _t.read_rows(input.barcodes),
            params.out_dir,
            gates=params.gates,
        )
        text = Path(result["report_path"]).read_text()
        Path(str(log)).write_text(text)
        print(text)

        verdict = result["verdict"]
        if not verdict["passed"]:
            reasons = []
            if verdict["mixed_orientation"]:
                reasons.append(
                    f"libraries disagree on barcode orientation "
                    f"({verdict['orientations']}) -- one set is reading the "
                    f"opposite strand and their counts are not comparable")
            for f in verdict["failures"][:10]:
                word = "below" if f["direction"] == "min" else "above"
                reasons.append(f"{f['sample_id']}: {f['check']} = {f['value']} "
                               f"is {word} {f['threshold']}")
            extra = len(verdict["failures"]) - 10
            if extra > 0:
                reasons.append(f"...and {extra} more")
            raise WorkflowError(
                "The QC gate failed:\n  " + "\n  ".join(reasons) +
                f"\n\nFull report: {result['report_path']}\n"
                f"Diagnose before continuing. To proceed anyway against your "
                f"better judgement, loosen [gates] in the experiment config.")


rule make_bundle:
    """Pack everything downstream needs into one small file."""
    input:
        matrix = os.path.join(RESULTS, "counts_barcode.tsv"),
        qc = os.path.join(RESULTS, "qc_summary.tsv"),
        report = os.path.join(RESULTS, "qc_report.txt"),
        samples = SAMPLES_TSV,
        barcodes = BARCODES,
    output:
        bundle = os.path.join(RESULTS, f"{EXPERIMENT}_bundle.zip")
    params:
        py = PY,
        experiment = EXPERIMENT,
        config_path = str(CONFIG_PATH),
        annotation = (f"--annotation {ANNOTATION}"
                      if ANNOTATION and Path(ANNOTATION).exists() else ""),
        read_qc_dir = COUNT_DIR,
        note = EXP.get("description", ""),
    log:
        os.path.join(LOGS, "bundle.log")
    resources:
        mem_mb = 4000, runtime = 20
    shell:
        r"""
        mkdir -p $(dirname {log}); exec > >(tee {log}) 2>&1
        {params.py} -m mpra.bundle write \
            --output {output.bundle} \
            --experiment {params.experiment} \
            --counts {input.matrix} \
            --samples {input.samples} \
            --barcodes {input.barcodes} \
            --config {params.config_path} \
            --qc-summary {input.qc} \
            --qc-report {input.report} \
            --read-qc-dir {params.read_qc_dir} \
            {params.annotation} \
            --note "{params.note}"
        """
