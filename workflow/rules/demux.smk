# ---------------------------------------------------------------------------
#  BCL -> per-sample FASTQ.
#
#  Skipped entirely when run.bcl_dir is empty; rule count then reads the
#  FASTQ you already have.
#
#  Two gates, because a wrong SampleSheet produces plausible-looking
#  garbage rather than an error:
#    check_samplesheet   before four hours of demultiplexing
#    undetermined        after it, before anything downstream
# ---------------------------------------------------------------------------


rule check_samplesheet:
    """Refuse to demultiplex against a sheet that cannot be right."""
    input:
        sheet = SAMPLESHEET if SAMPLESHEET else []
    output:
        ok = os.path.join(WORK, "samplesheet_ok.txt")
    log:
        os.path.join(LOGS, "check_samplesheet.log")
    resources:
        mem_mb = 2000, runtime = 10
    run:
        import csv as _csv

        rows = list(_csv.reader(open(input.sheet)))
        flat = [r[0].strip() if r else "" for r in rows]
        if "[Data]" not in flat:
            raise WorkflowError(f"{input.sheet}: no [Data] section")
        start = flat.index("[Data]") + 1
        header = [h.strip() for h in rows[start]]
        data = [r for r in rows[start + 1:] if r and r[0].strip()]
        if not data:
            raise WorkflowError(f"{input.sheet}: [Data] section is empty")
        if "Sample_ID" not in header:
            raise WorkflowError(
                f"{input.sheet}: [Data] has no Sample_ID column; found {header}")

        ids = [r[header.index("Sample_ID")].strip() for r in data]
        dupes = sorted({i for i in ids if ids.count(i) > 1})
        if dupes:
            raise WorkflowError(
                f"{input.sheet}: duplicate Sample_ID {dupes}. Duplicate names "
                f"make demultiplexing ambiguous.")

        notes = []
        for col in [c for c in header if c.lower().startswith("index")]:
            idx = header.index(col)
            vals = [r[idx].strip() for r in data if len(r) > idx and r[idx].strip()]
            if not vals:
                continue
            dup = sorted({v for v in vals if vals.count(v) > 1})
            if dup:
                raise WorkflowError(
                    f"{input.sheet}: duplicate {col} {dup} -- those samples "
                    f"would collide.")
            lengths = sorted({len(v) for v in vals})
            if len(lengths) > 1:
                raise WorkflowError(
                    f"{input.sheet}: {col} has mixed lengths {lengths}")
            # Minimum pairwise Hamming distance decides how many mismatches
            # are safe to allow.
            worst = min(
                (sum(a != b for a, b in zip(x, y))
                 for i, x in enumerate(vals) for y in vals[i + 1:]),
                default=99)
            notes.append(f"{col}: {len(vals)} indices, min pairwise "
                         f"Hamming distance {worst}")
            allowed = RUN.get("barcode_mismatches", 1)
            if worst <= 2 * allowed:
                raise WorkflowError(
                    f"{input.sheet}: {col} has minimum Hamming distance "
                    f"{worst}, which cannot support "
                    f"barcode_mismatches = {allowed}. Lower it to "
                    f"{(worst - 1) // 2} or fix the indices.")

        sheet_samples = set(ids)
        declared = set(SAMPLES)
        only_sheet = sorted(sheet_samples - declared)
        only_config = sorted(declared - sheet_samples)
        if only_config:
            raise WorkflowError(
                f"samples.tsv names libraries absent from the SampleSheet: "
                f"{only_config}")

        text = "\n".join([
            f"samplesheet: {input.sheet}",
            f"samples: {len(ids)}",
            *notes,
            f"in sheet but not in samples.tsv: {only_sheet or 'none'}",
            "OK",
        ])
        Path(output.ok).parent.mkdir(parents=True, exist_ok=True)
        Path(output.ok).write_text(text + "\n")
        Path(str(log)).parent.mkdir(parents=True, exist_ok=True)
        Path(str(log)).write_text(text + "\n")
        print(text)


rule stage_run:
    """Copy the run directory out of OAK before touching it.

    bcl-convert wants somewhere writable. Staging makes it structurally
    impossible for a mistyped path to write into the raw run.
    """
    input:
        ok = os.path.join(WORK, "samplesheet_ok.txt")
    output:
        marker = os.path.join(RUNDIR, ".staged")
    params:
        src = BCL_DIR,
        dst = RUNDIR,
    log:
        os.path.join(LOGS, "stage_run.log")
    resources:
        mem_mb = 4000, runtime = 120
    shell:
        r"""
        mkdir -p $(dirname {log}); exec > >(tee {log}) 2>&1
        test -d "{params.src}" || {{ echo "run.bcl_dir does not exist: {params.src}"; exit 1; }}
        mkdir -p {params.dst}
        # Thumbnails and logs are large and useless here.
        rsync -a --chmod=u+rwX \
              --exclude 'Thumbnail_Images/' --exclude 'Images/' \
              --exclude 'Logs/' --exclude 'Recipe/' \
              "{params.src}/" "{params.dst}/"
        du -sh {params.dst}
        touch {output.marker}
        """


rule demux:
    """bcl-convert, falling back to bcl2fastq if that is what the cluster has."""
    input:
        marker = os.path.join(RUNDIR, ".staged"),
        sheet = SAMPLESHEET if SAMPLESHEET else [],
    output:
        done = os.path.join(DEMUX_DIR, ".done")
    params:
        rundir = RUNDIR,
        outdir = DEMUX_DIR,
        no_lane_split = "true" if RUN.get("no_lane_splitting", True) else "false",
        mismatches = RUN.get("barcode_mismatches", 1),
    threads: 8
    log:
        os.path.join(LOGS, "demux.log")
    resources:
        mem_mb = 24000, runtime = 240
    shell:
        r"""
        mkdir -p $(dirname {log}); exec > >(tee {log}) 2>&1
        mkdir -p {params.outdir}

        if command -v bcl-convert >/dev/null 2>&1; then
            echo "using bcl-convert"
            bcl-convert \
                --bcl-input-directory {params.rundir} \
                --output-directory {params.outdir} \
                --sample-sheet {input.sheet} \
                --force \
                --no-lane-splitting {params.no_lane_split} \
                --bcl-num-conversion-threads {threads} \
                --bcl-num-compression-threads {threads}
        elif command -v bcl2fastq >/dev/null 2>&1; then
            echo "bcl-convert not found; using bcl2fastq"
            LANE_FLAG=""
            if [ "{params.no_lane_split}" = "true" ]; then LANE_FLAG="--no-lane-splitting"; fi
            bcl2fastq \
                --runfolder-dir {params.rundir} \
                --output-dir {params.outdir} \
                --sample-sheet {input.sheet} \
                --use-bases-mask Y*,I* \
                $LANE_FLAG \
                --barcode-mismatches {params.mismatches} \
                -p {threads}
        else
            echo "Neither bcl-convert nor bcl2fastq is on PATH."
            echo "On Sherlock try:  ml spider bcl-convert   or   ml spider bcl2fastq"
            echo "Then add the module to scripts/env_sherlock.sh."
            exit 1
        fi
        touch {output.done}
        """


rule check_undetermined:
    """Stop if too many reads failed to demultiplex.

    A high undetermined fraction almost always means a wrong index in the
    SampleSheet, and the per-sample FASTQ that come out of it look normal.
    """
    input:
        done = os.path.join(DEMUX_DIR, ".done")
    output:
        report = os.path.join(RESULTS, "undetermined.txt")
    params:
        demux = DEMUX_DIR,
        limit = RUN.get("max_undetermined_frac", 0.20),
    log:
        os.path.join(LOGS, "check_undetermined.log")
    resources:
        mem_mb = 2000, runtime = 20
    run:
        import csv as _csv
        import gzip as _gzip

        Path(output.report).parent.mkdir(parents=True, exist_ok=True)
        stats = Path(params.demux) / "Reports" / "Demultiplex_Stats.csv"
        lines = []
        frac = None

        if stats.exists():
            rows = list(_csv.DictReader(open(stats)))
            col = next((c for c in rows[0] if "Read" in c and "Number" in c), None)
            if col:
                def n(r):
                    return int(str(r[col]).replace(",", "") or 0)
                total = sum(n(r) for r in rows)
                undet = sum(n(r) for r in rows
                            if str(r.get("SampleID", "")).lower().startswith(
                                "undetermined"))
                frac = undet / total if total else 0.0
                lines.append(f"{undet:,} of {total:,} reads undetermined "
                             f"({frac:.2%})")
        if frac is None:
            # No report (bcl2fastq layout, or a tool that does not write one):
            # fall back to the size of the Undetermined FASTQ.
            undet_files = list(Path(params.demux).rglob("Undetermined*_R1_*.fastq.gz"))
            other = [p for p in Path(params.demux).rglob("*_R1_*.fastq.gz")
                     if not p.name.startswith("Undetermined")]
            u = sum(p.stat().st_size for p in undet_files)
            o = sum(p.stat().st_size for p in other)
            frac = u / (u + o) if (u + o) else 0.0
            lines.append(f"no Demultiplex_Stats.csv; estimated from file sizes: "
                         f"{frac:.2%} undetermined")

        lines.append(f"limit: {params.limit:.0%}")
        verdict = "PASS" if frac <= params.limit else "FAIL"
        lines.append(verdict)
        Path(output.report).write_text("\n".join(lines) + "\n")
        print("\n".join(lines))
        if verdict == "FAIL":
            raise WorkflowError(
                f"{frac:.1%} of reads are undetermined, above the "
                f"{params.limit:.0%} limit. This normally means a wrong or "
                f"missing index in the SampleSheet. Fix it and rerun rather "
                f"than carrying on.")


rule link_fastq:
    """Give every library a stable name, whatever the demultiplexer chose."""
    input:
        undet = os.path.join(RESULTS, "undetermined.txt")
    output:
        r1 = os.path.join(FASTQ_DIR, "{sample}_R1.fastq.gz")
    params:
        demux = DEMUX_DIR,
    log:
        os.path.join(LOGS, "link_{sample}.log")
    resources:
        mem_mb = 2000, runtime = 20
    shell:
        r"""
        mkdir -p $(dirname {log}); exec > >(tee {log}) 2>&1
        mkdir -p $(dirname {output.r1})
        mapfile -t hits < <(find {params.demux} -name '{wildcards.sample}_S*_R1_*.fastq.gz' | sort)
        if [ ${{#hits[@]}} -eq 0 ]; then
            echo "no demultiplexed Read1 for {wildcards.sample} under {params.demux}"
            exit 1
        elif [ ${{#hits[@]}} -eq 1 ]; then
            ln -sf "${{hits[0]}}" {output.r1}
        else
            # Lane splitting was left on. gzip members concatenate cleanly,
            # so cat is correct here and far cheaper than recompressing.
            echo "merging ${{#hits[@]}} lane files"
            cat "${{hits[@]}}" > {output.r1}
        fi
        ls -lL {output.r1}
        """
