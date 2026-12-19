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
"""Part 2 -- assign roles and compare whatever you like.

Starts from the activity table Part 1 produces. Here you decide what the
constructs are, build groups out of them, and run comparisons. The test is
chosen for you from the shape of the data you selected, and the reasoning
is shown every time rather than buried.

    marimo edit notebooks/02_compare.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="MPRA comparisons")


@app.cell
def _():
    import sys
    import tempfile
    from pathlib import Path

    import altair as alt
    import marimo as mo
    import numpy as np
    import pandas as pd

    def _ensure_mpra_importable():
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
    from mpra import compare as compare_mod
    from mpra import mpranalyze as mpranalyze_mod
    from mpra import synergy as synergy_mod
    from mpra.bundle import open_bundle
    from mpra import locate as locate_mod

    alt.data_transformers.disable_max_rows()
    return (
        Path,
        activity_mod,
        alt,
        compare_mod,
        locate_mod,
        mo,
        mpranalyze_mod,
        open_bundle,
        pd,
        tempfile,
    )


@app.cell
def _(mo):
    mo.md(r"""
    # MPRA comparisons

    Part 1 produced an activity table and asked nothing of you. This part is
    the opposite: everything here is a choice, and each one is recorded.

    1. **Label the constructs** — what is an enhancer, a silencer, a
       candidate, a control. Saved back to a TSV so the labels outlive the
       session and the command-line pipeline sees them too.
    2. **Build groups** from those labels.
    3. **Compare** any two groups. The test follows from the data you
       selected, and the reasoning is shown.
    4. **Collect** comparisons into a set and correct across them together.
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
def _(
    Path,
    activity_mod,
    bundle_picker,
    bundle_upload,
    mo,
    open_bundle,
    tempfile,
):
    if bundle_upload.value:
        _tmp = Path(tempfile.mkdtemp()) / bundle_upload.value[0].name
        _tmp.write_bytes(bundle_upload.value[0].contents)
        _bundle_path = _tmp
    elif bundle_picker.value:
        _bundle_path = Path(bundle_picker.value)
    else:
        _bundle_path = None

    mo.stop(_bundle_path is None,
            mo.md("/// attention | Load a bundle to continue ///"))

    bundle = open_bundle(_bundle_path)
    with mo.capture_stdout():
        cfg = bundle.to_run_config(tempfile.mkdtemp())
        activity_all = activity_mod.compute(cfg)

    # Where edited labels are written. Next to the bundle when that is a
    # real folder on disk, so they travel with the run.
    labels_path = (_bundle_path.parent / "labels.tsv"
                   if _bundle_path.parent.is_dir() else
                   Path(tempfile.mkdtemp()) / "labels.tsv")
    mo.md(f"Loaded **{bundle.run_id}** — {len(activity_all):,} barcode × "
          f"biorep rows, {activity_all.plasmid_id.nunique()} plasmids.")
    return activity_all, bundle, cfg, labels_path


@app.cell
def _(mo):
    mo.md(r"""
    ---
    ## 1. Label the constructs

    Edit `label` and `group` below. `label` is what the construct *is*;
    `group` is a free-text tag for collecting constructs you want to treat
    together. Both are yours to define — nothing downstream assumes
    particular values.

    Existing `role` and `cre` columns come from the run's annotation and are
    shown for reference.
    """)
    return


@app.cell
def _(activity_all, labels_path, mo, pd):
    _base = (activity_all[["plasmid_id", "promoter", "cre", "role"]]
             .drop_duplicates().sort_values(["promoter", "cre", "plasmid_id"])
             .reset_index(drop=True))

    # Reload anything saved earlier so edits survive a restart.
    if labels_path.exists():
        _saved = pd.read_csv(labels_path, sep="\t", dtype=str).fillna("")
        _base = _base.merge(_saved[["plasmid_id", "label", "group"]],
                            on="plasmid_id", how="left")
    for _c in ("label", "group"):
        if _c not in _base.columns:
            _base[_c] = ""
    _base[["label", "group"]] = _base[["label", "group"]].fillna("")

    # A first guess from the annotation, so the table is not empty on day
    # one. Anything already saved wins over the guess.
    _guess = {"noTFBS": "control", "candidate_silencer": "candidate",
              "silencer": "silencer", "ePPIF": "enhancer",
              "bg_enhancer": "negative control"}
    _blank = _base.label == ""
    _base.loc[_blank, "label"] = _base.loc[_blank, "cre"].map(_guess).fillna("")

    label_editor = mo.ui.data_editor(_base, label="Construct labels")
    mo.vstack([
        label_editor,
        mo.md(f"*Saving writes `{labels_path}`.*"),
    ])
    return (label_editor,)


@app.cell
def _(labels_path, mo):
    save_labels = mo.ui.run_button(label="Save labels to TSV")
    mo.hstack([save_labels,
               mo.md(f"`{labels_path.name}` in `{labels_path.parent}`")],
              justify="start")
    return (save_labels,)


@app.cell
def _(label_editor, labels_path, mo, save_labels):
    if save_labels.value:
        label_editor.value.to_csv(labels_path, sep="\t", index=False)
        _msg = mo.callout(
            mo.md(f"Saved {len(label_editor.value)} rows to `{labels_path}`."),
            kind="success")
    else:
        _msg = mo.md("")
    _msg
    return


@app.cell
def _(activity_all, label_editor):
    # Everything below works off this frame: activity with the labels joined.
    labels = label_editor.value[["plasmid_id", "label", "group"]].copy()
    for _c in ("label", "group"):
        labels[_c] = labels[_c].fillna("").astype(str).str.strip()
    activity = activity_all.merge(labels, on="plasmid_id", how="left")
    activity[["label", "group"]] = activity[["label", "group"]].fillna("")
    return (activity,)


@app.cell
def _(mo):
    mo.md(r"""
    ---
    ## 2. Build two groups

    Pick constructs for each side. Filter by any column first to narrow the
    list, then select the plasmids themselves. Leave side B empty to test
    side A against a fixed value instead.
    """)
    return


@app.cell
def _(activity, cfg, mo):
    _value_cols = [c for c in activity.columns
                   if c.startswith(("A_", "R_")) and activity[c].notna().any()]
    value_picker = mo.ui.dropdown(
        options=_value_cols,
        value=cfg.stats["value_column"] if cfg.stats["value_column"]
        in _value_cols else _value_cols[0],
        label="Quantity to compare")
    quality_picker = mo.ui.dropdown(
        options={"only barcodes that passed depth floors": "pass",
                 "every barcode, including flagged": "all"},
        value="only barcodes that passed depth floors", label="Barcodes")
    agg_picker = mo.ui.dropdown(
        options={"barcode × biorep (most power)": "barcode",
                 "barcode, averaged over bioreps": "barcode_mean",
                 "biorep (most conservative)": "biorep"},
        value="barcode × biorep (most power)", label="One observation is")
    mo.hstack([value_picker, quality_picker, agg_picker], justify="start")
    return agg_picker, quality_picker, value_picker


@app.cell
def _(activity, quality_picker):
    pool = activity if quality_picker.value == "all" \
        else activity[activity.quality == "pass"]
    return (pool,)


@app.cell
def _(mo, pool):
    def _facet(col, label):
        opts = sorted({v for v in pool[col].astype(str) if v})
        return mo.ui.multiselect(options=opts, value=[], label=label)

    a_promoter = _facet("promoter", "promoter")
    a_label = _facet("label", "label")
    a_group = _facet("group", "group")
    b_promoter = _facet("promoter", "promoter")
    b_label = _facet("label", "label")
    b_group = _facet("group", "group")
    return a_group, a_label, a_promoter, b_group, b_label, b_promoter


@app.cell
def _(a_group, a_label, a_promoter, b_group, b_label, b_promoter, mo, pool):
    def _narrow(frame, promoter, label, group):
        d = frame
        if promoter.value:
            d = d[d.promoter.astype(str).isin(promoter.value)]
        if label.value:
            d = d[d.label.astype(str).isin(label.value)]
        if group.value:
            d = d[d.group.astype(str).isin(group.value)]
        return d

    narrowed_a = _narrow(pool, a_promoter, a_label, a_group)
    narrowed_b = _narrow(pool, b_promoter, b_label, b_group)

    def _choices(frame):
        d = frame[["plasmid_id", "cre", "label"]].drop_duplicates()
        return {f"{r.plasmid_id}  ({r.cre or '?'}"
                + (f", {r.label}" if r.label else "") + ")": r.plasmid_id
                for r in d.sort_values("plasmid_id").itertuples()}

    a_plasmids = mo.ui.multiselect(
        options=_choices(narrowed_a), value=[],
        label=f"Group A plasmids ({narrowed_a.plasmid_id.nunique()} available)")
    b_plasmids = mo.ui.multiselect(
        options=_choices(narrowed_b), value=[],
        label=f"Group B plasmids ({narrowed_b.plasmid_id.nunique()} available)")

    a_name = mo.ui.text(value="Group A", label="name")
    b_name = mo.ui.text(value="Group B", label="name")

    mo.hstack([
        mo.vstack([mo.md("### Group A"), a_promoter, a_label, a_group,
                   a_plasmids, a_name]),
        mo.vstack([mo.md("### Group B"), b_promoter, b_label, b_group,
                   b_plasmids, b_name]),
    ], widths=[1, 1], gap=2)
    return a_name, a_plasmids, b_name, b_plasmids


@app.cell
def _(a_plasmids, b_plasmids, mo, pool):
    group_a = pool[pool.plasmid_id.isin(a_plasmids.value)]
    group_b = pool[pool.plasmid_id.isin(b_plasmids.value)]
    mo.stop(group_a.empty,
            mo.callout(mo.md("Select at least one plasmid for **Group A**."),
                       kind="neutral"))
    return group_a, group_b


@app.cell
def _(mo):
    mo.md(r"""
    ---
    ## 3. The comparison

    The test below follows from what you selected: whether the two sides
    share barcodes, how many observations there are, and how heavy-tailed
    they are. Change *One observation is* above to see how much the answer
    depends on that choice — on this data it is the single largest lever.
    """)
    return


@app.cell
def _(agg_picker, compare_mod, group_a, group_b, mo, value_picker):
    _b = None if group_b.empty else group_b
    advice = compare_mod.advise(group_a, _b, value_picker.value,
                                agg_picker.value)
    mo.callout(mo.md(advice.summary()),
               kind="info" if not advice.cautions else "warn")
    return


@app.cell
def _(
    a_name,
    agg_picker,
    b_name,
    compare_mod,
    group_a,
    group_b,
    mo,
    value_picker,
):
    _b = None if group_b.empty else group_b
    result = compare_mod.run(
        group_a, _b, value_picker.value,
        label_a=a_name.value,
        label_b=b_name.value if not group_b.empty else "0",
        aggregation=agg_picker.value)

    _fc = result["fold_change"]
    _dir = "higher" if result["estimate"] > 0 else "lower"
    mo.md(f"""
    ### {result['label_a']} vs {result['label_b']}

    | | |
    |---|---|
    | effect | **{result['estimate']:+.3f} log2** ({_fc:.2f}× , {_dir}) |
    | 95% CI | {result['ci_low']:+.3f} to {result['ci_high']:+.3f} |
    | test | `{result['test']}` |
    | p | **{result['p']:.3g}** (floor for this design: {result['p_floor']:.1e}) |
    | p, parametric | {result['p_parametric']:.3g} |
    | n | {result['n_a']} vs {result['n_b'] or '—'} |
    | mean A | {result['mean_a']:+.3f} [{result['ci_low_a']:+.3f}, {result['ci_high_a']:+.3f}] |
    | mean B | {result['mean_b']:+.3f} [{result['ci_low_b']:+.3f}, {result['ci_high_b']:+.3f}] |
    """)
    return (result,)


@app.cell
def _(
    agg_picker,
    alt,
    compare_mod,
    group_a,
    group_b,
    mo,
    pd,
    result,
    value_picker,
):
    _v = value_picker.value
    _parts = []
    for _frame, _label in ((group_a, result["label_a"]),
                           (group_b, result["label_b"])):
        if _frame is None or _frame.empty:
            continue
        _d = compare_mod.aggregate(_frame, _v, agg_picker.value).copy()
        _d["side"] = _label
        _parts.append(_d)
    plot_df = pd.concat(_parts, ignore_index=True)

    _points = alt.Chart(plot_df).mark_circle(size=90, opacity=0.75).encode(
        x=alt.X("side:N", title=None, sort=[result["label_a"],
                                            result["label_b"]]),
        y=alt.Y(f"{_v}:Q", title=f"{_v} (log2)", scale=alt.Scale(zero=False)),
        xOffset=alt.XOffset("jitter:Q"),
        color=alt.Color("plasmid_id:N", legend=alt.Legend(columns=2,
                                                          symbolLimit=30)),
        tooltip=["barcode_id", "plasmid_id", "cre", "label", "biorep",
                 alt.Tooltip(f"{_v}:Q", format=".3f")],
    ).transform_calculate(jitter="random()").properties(width=380, height=420)

    _mean = alt.Chart(plot_df).mark_tick(
        thickness=3, size=70, color="black").encode(
        x=alt.X("side:N", sort=[result["label_a"], result["label_b"]]),
        y=alt.Y(f"mean({_v}):Q"),
    )
    mo.vstack([
        mo.md("Each point is one observation at the unit you chose; the bar "
              "is the group mean."),
        mo.ui.altair_chart(_points + _mean, chart_selection=False),
    ])
    return


@app.cell
def _(mo):
    mo.md(r"""
    ---
    ## 4. Collect comparisons

    A p-value only means something once you have fixed how many comparisons
    are in the set. Add the comparisons you care about, then correct across
    all of them at once.
    """)
    return


@app.cell
def _(mo):
    get_saved, set_saved = mo.state([])
    return get_saved, set_saved


@app.cell
def _(get_saved, mo, result, set_saved):
    add_button = mo.ui.button(
        label="Add this comparison",
        on_click=lambda _: set_saved(get_saved() + [
            {k: v for k, v in result.items() if not k.startswith("_")}]))
    clear_button = mo.ui.button(
        label="Clear all", on_click=lambda _: set_saved([]))
    mo.hstack([add_button, clear_button,
               mo.md(f"**{len(get_saved())}** collected")], justify="start")
    return


@app.cell
def _(compare_mod, get_saved, mo):
    saved_table = compare_mod.run_many(get_saved())
    mo.stop(saved_table.empty,
            mo.md("*Nothing collected yet — add a comparison above.*"))
    mo.vstack([
        mo.ui.table(saved_table.round(4), selection=None, page_size=25),
        mo.md(f"`q` is Benjamini–Hochberg across these "
              f"{len(saved_table)} comparison(s). Adding another changes "
              f"every q in the table, which is the point of correcting as a "
              f"set."),
        mo.download(saved_table.to_csv(index=False).encode(),
                    filename="comparisons.csv", label="Download"),
    ])
    return (saved_table,)


@app.cell
def _(alt, mo, saved_table):
    mo.stop(saved_table.empty or len(saved_table) < 2, mo.md(""))
    _d = saved_table.copy()
    _d["comparison"] = _d.label_a + " vs " + _d.label_b
    _bars = alt.Chart(_d).mark_point(size=110, filled=True).encode(
        y=alt.Y("comparison:N", title=None, sort="-x"),
        x=alt.X("estimate:Q", title="effect (log2)"),
        color=alt.condition(alt.datum.q < 0.05, alt.value("#d6604d"),
                            alt.value("#999999")),
        tooltip=["comparison", "test", "n_a", "n_b",
                 alt.Tooltip("estimate:Q", format=".3f"),
                 alt.Tooltip("p:Q", format=".3g"),
                 alt.Tooltip("q:Q", format=".3g")],
    )
    _err = alt.Chart(_d).mark_rule(size=2).encode(
        y=alt.Y("comparison:N", sort="-x"),
        x="ci_low:Q", x2="ci_high:Q",
        color=alt.condition(alt.datum.q < 0.05, alt.value("#d6604d"),
                            alt.value("#cccccc")),
    )
    _zero = alt.Chart(_d).mark_rule(
        color="black", strokeDash=[4, 4]).encode(x=alt.datum(0))
    mo.vstack([
        mo.md("### Collected effects (95% CI, red where q < 0.05)"),
        mo.ui.altair_chart(_err + _bars + _zero, chart_selection=False),
    ])
    return


@app.cell
def _(mo):
    mo.md(r"""
    ---
    ## 5. MPRAnalyze cross-check (optional)

    MPRAnalyze fits a gamma-Poisson model to the DNA and RNA counts directly
    rather than to their log ratio. It assumes the barcodes of a construct
    are interchangeable replicates sharing one transcription rate — an
    assumption Part 1 shows is false for this data, which is why it is a
    cross-check and not the default.

    Where it is genuinely better is a treatment-versus-vehicle comparison,
    because its control-based correction removes a systemic shift that
    library-size normalisation alone leaves behind.

    Needs R with the MPRAnalyze package. Everything above works without it.
    """)
    return


@app.cell
def _(mo, mpranalyze_mod):
    _status = mpranalyze_mod.check_available()
    run_mpranalyze = mo.ui.run_button(label="Run MPRAnalyze cross-check",
                                      disabled=not _status.ok)
    mo.vstack([
        mo.callout(mo.md(_status.message),
                   kind="success" if _status.ok else "neutral"),
        run_mpranalyze if _status.ok else mo.md(""),
    ])
    return (run_mpranalyze,)


@app.cell
def _(group_a, group_b, mo, mpranalyze_mod, result, run_mpranalyze):
    mo.stop(not run_mpranalyze.value, mo.md(""))
    with mo.capture_stdout() as _log:
        _mp = mpranalyze_mod.compare_groups(
            group_a, group_b if not group_b.empty else None,
            label_a=result["label_a"], label_b=result["label_b"])
    mo.vstack([
        mo.md("### MPRAnalyze result"),
        mo.ui.table(_mp, selection=None) if _mp is not None and len(_mp)
        else mo.md("*No result returned.*"),
        mo.accordion({"R log": mo.md(f"```\n{_log.getvalue()}\n```")}),
    ])
    return


@app.cell
def _(bundle, labels_path, mo, saved_table):
    mo.md(f"""
    ---
    ### Session

    Run **{bundle.run_id}** · labels in `{labels_path}` ·
    {len(saved_table)} comparison(s) collected.

    Labels are saved to TSV, so the command-line pipeline and Part 1 see the
    same assignment. Collected comparisons download as CSV; they are not
    saved automatically, because an exploratory set and a reported set
    should not be the same artifact by accident.
    """)
    return


if __name__ == "__main__":
    app.run()
