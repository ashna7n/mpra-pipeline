"""Stage 6 -- the run report.

One markdown file recording what was run, on what data, with which
decisions, and what came out. Written on every run so that a result and its
provenance never get separated.
"""

from __future__ import annotations

import time
from pathlib import Path

from .config import describe


def write_report(cfg, act, qc_tables, results) -> str:
    """One markdown file recording what was run, on what, and what came out."""

    L = [f"# {cfg.run_id} -- MPRA analysis report", "",
         f"Config: `{cfg.config_path}`  ",
         f"Generated: {time.strftime('%Y-%m-%d %H:%M')}", "",
         "## Method", "", "```", describe(cfg), "```", ""]

    L += ["## Input", "",
          f"- barcode x biorep rows: {len(act):,}",
          f"- plasmids: {act.plasmid_id.nunique()}",
          f"- biological replicates: {sorted(act.biorep.unique())}"]
    if act.treatment.astype(str).str.len().gt(0).any():
        L.append(f"- treatment arms: {sorted(set(act.treatment))}")
    flagged = act[act.quality != "pass"]
    L.append(f"- flagged low depth (flagged, not dropped): {len(flagged)}")
    if len(flagged):
        L += ["", "| barcode | BR | DNA | RNA | reason |", "|---|---|---|---|---|"]
        L += [f"| {r.barcode_id} | {r.biorep} | {r.dna_count:,} | "
              f"{r.rna_count:,} | {r.quality_reason} |" for r in flagged.itertuples()]
    L.append("")

    rd = qc_tables.get("residual_distribution")
    if rd is not None and not rd.empty:
        r = rd.iloc[0].to_dict()
        L += ["## Distribution of the within-construct residual", "",
              "This is the quantity a construct-vs-reference t-test treats as "
              "normal sampling noise.", "",
              f"- n = {int(r['n']):,}, SD = {r['sd']:.3f} log2",
              f"- skew = {r['skew']:+.2f}, excess kurtosis = "
              f"{r['excess_kurtosis']:.1f} (normal is 0)",
              f"- D'Agostino normality p = {r['dagostino_p']:.2e} "
              f"({'rejected' if r['normal_rejected'] else 'not rejected'})", ""]

    bs = qc_tables.get("barcode_summary")
    if bs is not None and not bs.empty and "deviation_r" in bs.columns:
        r = bs.iloc[0].to_dict()
        L += ["## Are barcode offsets noise or fixed effects?", "",
              f"Correlating each barcode's deviation from its own construct's mean "
              f"between biological replicates gives r = {r['deviation_r']:.3f} "
              f"(n = {int(r['n_barcodes'])}).", "",
              f"**{r.get('interpretation', '')}**", "",
              "A correlation near zero would mean the within-construct spread is "
              "measurement noise and averaging barcodes is the right summary. A "
              "high correlation means the barcodes measure systematically "
              "different things, and the spread belongs in the error term.", ""]

    het = qc_tables.get("barcode_reproducibility")
    if het is not None and not het.empty and "heterogeneous" in het.columns:
        h = het[het.heterogeneous]
        L += [f"### Heterogeneous constructs "
              f"(barcode range > {cfg.qc['barcode_heterogeneity_log2_range']} log2): "
              f"{len(h)}", ""]
        if len(h):
            L += ["| plasmid | cre | range (log2) | most deviant barcode |",
                  "|---|---|---|---|"]
            L += [f"| {r.plasmid_id} | {r.cre} | {r.log2_range:.2f} | "
                  f"{r.most_deviant_barcode} |"
                  for r in h.sort_values('log2_range', ascending=False).itertuples()]
        L.append("")

    tr = qc_tables.get("techrep_correlation")
    if tr is not None and not tr.empty:
        L += ["## Replicate agreement", "",
              f"- technical replicates: Pearson r on log2 CPM, "
              f"{tr.pearson_r.min():.4f} to {tr.pearson_r.max():.4f} "
              f"across {len(tr)} pairs"]
    br = qc_tables.get("biorep_correlation")
    if br is not None and not br.empty:
        allrow = br[br.promoter == "(all)"]
        if not allrow.empty:
            L.append(f"- biological replicates: r = "
                     f"{allrow.pearson_r.iloc[0]:.4f} "
                     f"(n = {int(allrow.n_barcodes.iloc[0])} barcodes)")
    L.append("")

    if results is not None and not results.empty:
        L += ["## Results", ""]
        for fam, g in results.groupby("family"):
            L += [f"### {fam}", "",
                  f"{int(g.called.sum())} called of {len(g)} tests "
                  f"(alpha = {cfg.stats['alpha']}, "
                  f"{cfg.stats['fdr_method'].upper()} on {cfg.stats['fdr_scope']})", ""]
            cols = ["group", "test", "n1", "estimate", "ci_low", "ci_high",
                    "p", "q_used", "called"]
            cols = [c for c in cols if c in g.columns]
            top = g.sort_values("q_used").head(15)
            L += ["| " + " | ".join(cols) + " |",
                  "|" + "---|" * len(cols)]
            for r in top[cols].itertuples(index=False):
                cells = [f"{v:.4g}" if isinstance(v, float) else str(v) for v in r]
                L.append("| " + " | ".join(cells) + " |")
            if len(g) > 15:
                L.append("")
                L.append(f"_{len(g) - 15} further test(s) in statistics.tsv_")
            L.append("")

    L += ["## Outputs", "",
          f"- `activity.tsv` -- per barcode, per biorep",
          f"- `activity_summary.tsv` -- per plasmid",
          f"- `statistics.tsv` -- every test, both q-value scopes",
          f"- `qc/` -- quality tables",
          f"- `figures/` -- QC and result panels", ""]

    path = cfg.out("report.md")
    Path(path).write_text("\n".join(L))
    return str(path)
