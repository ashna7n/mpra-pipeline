# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "marimo",
#     "altair>=5.4",
#     "pandas>=2.0",
#     "numpy>=1.26",
#     "scipy>=1.11",
#     "matplotlib>=3.8",
#     # The mpra package itself is NOT listed. Run this notebook from a
#     # clone (pixi run nb1, or marimo edit) and it finds the package in the
#     # parent directory by itself.
#     #
#     # To run it in molab instead, push the repo to GitHub, make it public,
#     # and add this line:
#     #   "mpra-pipeline @ git+https://github.com/<you>/mpra-pipeline@main",
#     # Until then that line would point at a repo that does not exist, and
#     # any tool honouring this header (uv, molab) would fail on it.
# ]
# ///
"""Part 1 -- quality control and counts. Invariant: no choices to make here.

Takes a run bundle (counts + read QC, written on Sherlock) and produces
every quality check and the activity table. Nothing in this notebook
depends on which constructs are enhancers or silencers -- that is Part 2.

Run it locally with

    marimo edit notebooks/01_qc_and_counts.py

or open it in molab and drag a bundle into the sidebar.
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="MPRA QC and counts")


@app.cell
def _():
    import sys
    import tempfile
    from pathlib import Path

    import altair as alt
    import marimo as mo
    import numpy as np
    import pandas as pd
    from scipy import stats as sps

    def _ensure_mpra_importable():
        """Use the installed package, or fall back to a sibling checkout.

        In molab the PEP 723 header installs mpra-pipeline from GitHub. From
        a local clone there may be nothing installed, so look for the package
        directory next to or above this notebook before giving up.
        """
        try:
            import mpra  # noqa: F401
            return
        except ModuleNotFoundError:
            pass
        here = Path.cwd().resolve()
        for candidate in (here, *here.parents):
            if (candidate / "mpra" / "__init__.py").exists():
                sys.path.insert(0, str(candidate))
                return
        raise ModuleNotFoundError(
            "Could not find the mpra package. Install it with\n"
            "    pip install git+https://github.com/ashna7n/mpra-pipeline\n"
            "or open this notebook from inside a clone of that repo.")

    _ensure_mpra_importable()

    from mpra import activity as activity_mod
    from mpra import qc as qc_mod
    from mpra.bundle import open_bundle
    from mpra import locate as locate_mod

    alt.data_transformers.disable_max_rows()
    return (
        Path,
        activity_mod,
        alt,
        locate_mod,
        mo,
        np,
        open_bundle,
        pd,
        qc_mod,
        sps,
        tempfile,
    )


@app.cell
def _(mo):
    mo.md("""
    # MPRA quality control and counts

    This half of the analysis is fixed. It takes the run bundle written by
    the Sherlock job and produces the read-level QC, the count-level QC,
    and the per-barcode activity table. There is nothing to choose, so
    two runs processed here are directly comparable.

    Deciding what the constructs *are* -- enhancer, silencer, candidate,
    control -- happens in **Part 2**, which starts from the activity table
    this notebook writes.
    """)
    return


@app.cell
def _(locate_mod, mo):
    # Bundles are found wherever Oak is mounted, so there is no copy step:
    # the cluster publishes to Experiments/<NAME>/ and the file appears.
    _found = locate_mod.find_bundles()
    _options = {
        f"{r['experiment']}   ({r['size_kb']:.0f} KB)": r["path"]
        for r in _found
    }

    bundle_picker = mo.ui.dropdown(
        options=_options,
        value=next(iter(_options), None),
        label="Experiment",
    )
    bundle_upload = mo.ui.file(
        filetypes=[".zip"], kind="area",
        label="…or drop a bundle here (for molab, or a one-off)",
    )
    mo.vstack([
        mo.md("## Load a run"),
        bundle_picker if _options else mo.callout(
            mo.md("**No bundle found.**\n\n```\n"
                  + locate_mod.describe_search() + "\n```"), kind="neutral"),
        bundle_upload,
    ])
    return bundle_picker, bundle_upload


@app.cell
def _(Path, bundle_picker, bundle_upload, mo, open_bundle, tempfile):
    # An upload wins over the local pick, so dropping a file in molab always
    # does what you expect.
    if bundle_upload.value:
        _tmp = Path(tempfile.mkdtemp()) / bundle_upload.value[0].name
        _tmp.write_bytes(bundle_upload.value[0].contents)
        bundle_path = _tmp
    elif bundle_picker.value:
        bundle_path = Path(bundle_picker.value)
    else:
        bundle_path = None

    mo.stop(
        bundle_path is None,
        mo.md(
            """
            /// attention | No bundle loaded
            Pick one above, or produce one with

            ```
            bash scripts/run_sherlock.sh MPRA_3
            ```
            ///
            """
        ),
    )

    bundle = open_bundle(bundle_path)
    mo.md(f"""
    ### Loaded `{bundle.run_id}`

    ```
    {bundle.describe()}
    ```

    Checksums verified on load, so this is the data the counting job wrote.
    """)
    return (bundle,)


@app.cell
def _(activity_mod, bundle, mo, tempfile):
    # Unpack the bundle into a scratch directory and hand it to the same code
    # the command-line pipeline runs. The notebook holds no statistics of its
    # own, so a number here and a number from `mpra --steps activity` cannot
    # disagree.
    with mo.capture_stdout() as _log:
        cfg = bundle.to_run_config(tempfile.mkdtemp())
        act = activity_mod.compute(cfg)
    setup_log = _log.getvalue()
    return act, cfg, setup_log


@app.cell
def _(mo, setup_log):
    mo.accordion({"Pipeline log from loading and computing activity":
                  mo.md(f"```\n{setup_log or '(nothing to report)'}\n```")})
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ## 1. Read-level quality

    From the counting pass itself, on a systematic 1-in-50 sample of
    reads. Full FastQC reports for the same libraries are archived on Oak
    under `04_results/fastqc/` if you need the standard output.
    """)
    return


@app.cell
def _(bundle, mo, np, pd):
    rq = bundle.read_qc.copy()
    if rq.empty:
        read_quality_table = mo.md(
            "*This bundle predates read-quality collection. Recount to add it.*")
        per_pos = pd.DataFrame()
    else:
        _rows = []
        for _r in rq.itertuples():
            for _i, _q in enumerate(_r.per_position_mean_quality, start=1):
                _rows.append({"sample_id": _r.sample_id, "assay": _r.assay,
                              "cycle": _i, "mean_quality": _q,
                              "frac_below_q30":
                                  _r.per_position_frac_below_q30[_i - 1]})
        per_pos = pd.DataFrame(_rows)
        read_quality_table = mo.ui.table(
            rq[["sample_id", "assay", "biorep", "techrep", "n_reads_sampled",
                "modal_read_length", "frac_at_modal_length", "mean_quality",
                "mean_quality_barcode_region", "frac_reads_with_N"]]
            .round(4),
            selection=None, page_size=15,
        )
    lowest_q = float(np.nanmin(rq.mean_quality)) if not rq.empty else np.nan
    read_quality_table
    return lowest_q, per_pos, rq


@app.cell
def _(alt, mo, per_pos):
    mo.stop(per_pos.empty, mo.md(""))
    _base = alt.Chart(per_pos).encode(
        x=alt.X("cycle:Q", title="sequencing cycle"),
        color=alt.Color("assay:N", title="assay"),
        detail="sample_id:N",
        tooltip=["sample_id", "cycle", "mean_quality", "frac_below_q30"],
    )
    _q = _base.mark_line(opacity=0.6).encode(
        y=alt.Y("mean_quality:Q", title="mean Phred quality",
                scale=alt.Scale(zero=False)),
    ).properties(width=430, height=240, title="Per-cycle quality")
    _b = _base.mark_line(opacity=0.6).encode(
        y=alt.Y("frac_below_q30:Q", title="fraction of bases below Q30"),
    ).properties(width=430, height=240, title="Fraction below Q30")
    mo.ui.altair_chart(_q | _b, chart_selection=False, legend_selection=False)
    return


@app.cell
def _(bundle, lowest_q, mo, np, rq):
    _notes = []
    if not rq.empty:
        if lowest_q < 30:
            _notes.append(f"Lowest library mean quality is Q{lowest_q:.1f}. "
                          f"Below Q30 is worth looking at before trusting the "
                          f"counts.")
        _bcq = rq.mean_quality_barcode_region.min()
        if np.isfinite(_bcq) and _bcq < 30:
            _notes.append(f"Barcode-region quality drops to Q{_bcq:.1f}. The "
                          f"barcode occupies the first cycles, so this hits "
                          f"matching directly.")
        _lens = rq.frac_at_modal_length.min()
        if np.isfinite(_lens) and _lens < 0.95:
            _notes.append(f"One library has only {_lens:.0%} of reads at its "
                          f"modal length — check for trimming or adapter "
                          f"read-through.")
    _s = bundle.qc_summary
    if not _s.empty:
        if "match_rate" in _s and _s.match_rate.min() < 0.8:
            _notes.append(f"Lowest barcode match rate is "
                          f"{_s.match_rate.min():.1%}.")
        _orients = sorted({o for o in _s.get("orientation_used", []) if o})
        if len(_orients) > 1:
            _notes.append(f"Libraries disagree on barcode orientation "
                          f"({_orients}). One set is reading the opposite "
                          f"strand, so their counts are not comparable.")

    mo.callout(
        mo.md("**Nothing flagged in the read-level metrics.**")
        if not _notes else
        mo.md("**Worth a look**\n\n" + "\n".join(f"- {n}" for n in _notes)),
        kind="success" if not _notes else "warn",
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ## 2. Counting and library composition

    Where the reads went, how deep each barcode is, and whether a few
    barcodes have taken over the pool.
    """)
    return


@app.cell
def _(bundle, mo):
    # The cluster already wrote this in words. Showing it here means the
    # number you plot and the number the gate checked are the same number.
    mo.accordion({
        "QC report written on the cluster":
            mo.md(f"```\n{bundle.qc_report}\n```") if bundle.qc_report
            else mo.md("*This bundle predates the cluster QC report.*")
    })
    return


@app.cell
def _(bundle, mo):
    _s = bundle.qc_summary
    mo.stop(_s.empty, mo.md("*No counting QC in this bundle.*"))
    _cols = [c for c in ("reads_matched", "reads_unmatched",
                         "reads_ambiguous_1mm", "reads_anchor_missing",
                         "reads_polyg") if c in _s.columns]
    fate = _s.melt(id_vars=["sample_id", "assay"], value_vars=_cols,
                   var_name="fate", value_name="reads")
    fate["fate"] = fate.fate.str.replace("reads_", "", regex=False)
    fate["frac"] = fate.reads / fate.groupby("sample_id").reads.transform("sum")

    _show = [c for c in ("sample_id", "assay", "biorep", "techrep",
                         "total_reads", "frac_barcode_extracted", "match_rate",
                         "frac_polyg_of_extracted", "barcodes_detected",
                         "barcodes_designed", "orientation_used",
                         "frac_hit_fwd", "frac_hit_rc") if c in _s.columns]
    mo.ui.table(_s[_show].round(4), selection=None, page_size=15,
                label="Per library. orientation_used is the strand the probe "
                      "chose; frac_hit_fwd and frac_hit_rc are what it saw.")
    return (fate,)


@app.cell
def _(alt, fate, mo):
    _c = alt.Chart(fate).mark_bar().encode(
        y=alt.Y("sample_id:N", title=None, sort="-x"),
        x=alt.X("frac:Q", title="fraction of reads", stack="normalize"),
        color=alt.Color("fate:N", title="read fate",
                        scale=alt.Scale(scheme="tableau10")),
        tooltip=["sample_id", "fate", "reads", alt.Tooltip("frac:Q", format=".2%")],
    ).properties(width=620, height=22 * fate.sample_id.nunique(),
                 title="Where every read went")
    mo.ui.altair_chart(_c, chart_selection=False)
    return


@app.cell
def _(act, cfg, mo, qc_mod):
    with mo.capture_stdout() as _qlog:
        qc_tables = qc_mod.run(cfg, act)
    qc_log = _qlog.getvalue()
    return qc_log, qc_tables


@app.cell
def _(mo, qc_tables):
    mo.ui.table(qc_tables["pooled_depth"].round(1), selection=None,
                label="Pooled depth per barcode — read the depth floor off this, "
                      "do not guess it")
    return


@app.cell
def _(act, alt, mo, np):
    _d = act.copy()
    _d["log10_dna"] = np.log10(_d.dna_count.clip(lower=1))
    _d["log10_rna"] = np.log10(_d.rna_count.clip(lower=1))
    _c = alt.Chart(_d).mark_circle(size=55, opacity=0.65).encode(
        x=alt.X("log10_dna:Q", title="log10 pooled DNA count"),
        y=alt.Y("log10_rna:Q", title="log10 pooled RNA count"),
        color=alt.Color("quality:N",
                        scale=alt.Scale(domain=["pass", "low_depth"],
                                        range=["#2166ac", "#d6604d"])),
        shape=alt.Shape("biorep:N", title="biorep"),
        tooltip=["barcode_id", "plasmid_id", "cre", "biorep", "dna_count",
                 "rna_count", "quality_reason",
                 alt.Tooltip("A_full:Q", format=".3f")],
    ).properties(width=620, height=420,
                 title="DNA against RNA depth — flagged barcodes in red")
    mo.vstack([
        mo.md("### Depth, barcode by barcode"),
        mo.md("Points off the diagonal have DNA without RNA, or the reverse. "
              "Hover to identify them."),
        mo.ui.altair_chart(_c),
    ])
    return


@app.cell
def _(mo, qc_tables):
    _j = qc_tables["jackpot"]
    _col = [c for c in _j.columns if c.startswith("top")][0]
    mo.vstack([
        mo.md("### Jackpotting"),
        mo.md(f"Share of reads held by the top barcodes. A pool dominated by "
              f"a few barcodes has effectively lost the rest of its library. "
              f"**{int(_j.flag.sum())} of {len(_j)}** libraries are flagged."),
        mo.ui.table(_j.round(4), selection=None, page_size=15),
    ])
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ## 3. Replicates

    Technical replicates should agree almost perfectly; biological
    replicates are the real test.
    """)
    return


@app.cell
def _(mo, qc_tables):
    _t = qc_tables["techrep_correlation"]
    _b = qc_tables.get("biorep_correlation")
    mo.hstack([
        mo.vstack([mo.md("**Technical replicates** (Pearson r on log2 CPM)"),
                   mo.ui.table(_t.round(4), selection=None, page_size=10)]),
        mo.vstack([mo.md("**Biological replicates**, overall and per promoter"),
                   mo.ui.table(_b.round(4) if _b is not None else [],
                               selection=None, page_size=10)]),
    ], widths=[1, 1])
    return


@app.cell
def _(act, alt, cfg, mo, sps):
    _value = cfg.stats["value_column"]
    _piv = act.pivot_table(index=["barcode_id", "plasmid_id", "cre", "role"],
                           columns="biorep", values=_value).dropna()
    _piv = _piv.reset_index()
    _bioreps = [c for c in _piv.columns if isinstance(c, (int, float))]
    mo.stop(len(_bioreps) < 2,
            mo.md("*Only one biological replicate — nothing to correlate.*"))
    _a, _b = _bioreps[0], _bioreps[1]
    _piv = _piv.rename(columns={_a: "br_a", _b: "br_b"})
    _piv["delta"] = (_piv.br_b - _piv.br_a).round(4)
    _r = sps.pearsonr(_piv.br_a, _piv.br_b).statistic

    # Deliberately a single unlayered mark: a layered altair chart cannot
    # hand its selection back as a dataframe, and the selection is the whole
    # point of this panel. The identity line is replaced by equal axis
    # domains plus `delta` (biorep difference) in the tooltip and colour.
    _lo = float(min(_piv.br_a.min(), _piv.br_b.min()))
    _hi = float(max(_piv.br_a.max(), _piv.br_b.max()))
    _pad = 0.04 * (_hi - _lo or 1.0)
    _dom = [_lo - _pad, _hi + _pad]
    _lim = float(_piv.delta.abs().max() or 1.0)

    biorep_chart = mo.ui.altair_chart(
        alt.Chart(_piv).mark_circle(size=60, opacity=0.75).encode(
            x=alt.X("br_a:Q", title=f"{_value}, biorep {_a}",
                    scale=alt.Scale(domain=_dom)),
            y=alt.Y("br_b:Q", title=f"{_value}, biorep {_b}",
                    scale=alt.Scale(domain=_dom)),
            color=alt.Color("delta:Q", title="biorep 2 − biorep 1",
                            scale=alt.Scale(scheme="redblue", reverse=True,
                                            domain=[-_lim, _lim])),
            tooltip=["barcode_id", "plasmid_id", "cre", "role",
                     alt.Tooltip("br_a:Q", format=".3f"),
                     alt.Tooltip("br_b:Q", format=".3f"),
                     alt.Tooltip("delta:Q", format=".3f")],
        ).properties(
            width=560, height=520,
            title=f"Biological replicate agreement — r = {_r:.3f}, "
                  f"n = {len(_piv)} barcodes (axes share a scale, so the "
                  f"identity line is the diagonal)"))
    mo.vstack([
        mo.md("### Outlier explorer"),
        mo.md("Drag a box to select points; the table below lists exactly what "
              "you selected, so an outlier on the plot becomes a barcode id "
              "you can act on."),
        biorep_chart,
    ])
    return (biorep_chart,)


@app.cell
def _(biorep_chart, mo, pd):
    # Before anything is selected (and when running headless) `.value` is
    # marimo's UndefinedType rather than a frame, so normalise it first.
    _raw = biorep_chart.value
    _sel = _raw if isinstance(_raw, pd.DataFrame) else pd.DataFrame()
    mo.vstack([
        mo.md(f"**{len(_sel)} barcode(s) selected**" if len(_sel)
              else "*Nothing selected — drag a box on the plot above to list "
                   "those points here.*"),
        mo.ui.table(_sel.round(4), selection=None, page_size=20)
        if len(_sel) else mo.md(""),
    ])
    return


@app.cell
def _(mo, qc_tables):
    _s = qc_tables.get("_barcode_summary")
    _r = qc_tables.get("residual_distribution")
    _parts = [mo.md("### Are the barcodes within a construct interchangeable?")]
    if _s is not None and not _s.empty and "deviation_r" in _s.columns:
        _row = _s.iloc[0].to_dict()
        _parts.append(mo.md(
            f"Each barcode's deviation from its own construct's mean, "
            f"correlated between biological replicates: "
            f"**r = {_row['deviation_r']:.3f}** over {int(_row['n_barcodes'])} "
            f"barcodes.\n\n"
            f"A value near zero would mean the within-construct spread is "
            f"measurement noise and averaging the barcodes is the right "
            f"summary. A high value means the barcodes measure systematically "
            f"different things, and that spread belongs in the error term — "
            f"which is why Part 2 defaults to a distribution-free test."))
    if _r is not None and not _r.empty:
        _rr = _r.iloc[0].to_dict()
        _parts.append(mo.md(
            f"Within-construct residual: excess kurtosis "
            f"**{_rr['excess_kurtosis']:.1f}** (normal is 0), skew "
            f"{_rr['skew']:+.2f}, normality "
            f"{'rejected' if _rr['normal_rejected'] else 'not rejected'}."))
    mo.vstack(_parts)
    return


@app.cell
def _(mo, qc_tables):
    _h = qc_tables.get("barcode_reproducibility")
    mo.stop(_h is None or _h.empty, mo.md(""))
    _bad = _h[_h.heterogeneous] if "heterogeneous" in _h.columns else _h.head(0)
    mo.vstack([
        mo.md(f"**{len(_bad)} construct(s) heterogeneous** — their barcodes "
              f"disagree by more than the configured range. Worth checking the "
              f"cloning before these reach a figure."),
        mo.ui.table(_h.round(3), selection=None, page_size=12),
    ])
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ## 4. Activity

    `A = log2(RNA CPM + 1) − log2(DNA CPM + 1)` per barcode, per
    biological replicate. Depth floors flag rather than drop, so nothing
    has disappeared — the `quality` column records what was flagged and
    why, and Part 2 decides what to admit.
    """)
    return


@app.cell
def _(act, mo):
    _flagged = act[act.quality != "pass"]
    mo.vstack([
        mo.md(f"**{len(act):,} barcode × biorep rows**, "
              f"{act.plasmid_id.nunique()} plasmids, "
              f"{len(_flagged)} flagged for low depth."),
        mo.ui.table(_flagged[["barcode_id", "plasmid_id", "promoter", "cre",
                              "biorep", "dna_count", "rna_count",
                              "quality_reason"]],
                    selection=None, page_size=25,
                    label="Flagged (kept, not dropped)")
        if len(_flagged) else mo.md("*Nothing flagged.*"),
    ])
    return


@app.cell
def _(act, activity_mod, cfg, mo):
    activity_summary = activity_mod.summarise(act, cfg.stats["value_column"])
    mo.ui.table(activity_summary.round(4), selection=None, page_size=20,
                label="Per plasmid, sorted by mean activity")
    return (activity_summary,)


@app.cell
def _(act, activity_summary, bundle, mo):
    _act_csv = act.to_csv(index=False).encode()
    _sum_csv = activity_summary.to_csv(index=False).encode()
    mo.vstack([
        mo.md("### Take it forward"),
        mo.md("Part 2 reads the activity table. Save it next to this notebook "
              "as `runs/<run>/activity.tsv`, or just open Part 2 — it can load "
              "the same bundle directly."),
        mo.hstack([
            mo.download(_act_csv, filename=f"{bundle.run_id}_activity.csv",
                        label="Download activity"),
            mo.download(_sum_csv, filename=f"{bundle.run_id}_activity_summary.csv",
                        label="Download per-plasmid summary"),
        ], justify="start"),
    ])
    return


@app.cell
def _(mo, qc_log):
    mo.accordion({"Full QC log": mo.md(f"```\n{qc_log}\n```")})
    return


if __name__ == "__main__":
    app.run()
