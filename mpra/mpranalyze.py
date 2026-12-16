"""Optional cross-check against MPRAnalyze.

MPRAnalyze (Ashuach et al., Genome Biology 2019,
doi:10.1186/s13059-019-1787-z) fits a gamma-Poisson model to DNA and RNA
counts directly, rather than to their log ratio. The DNA estimate enters
the RNA model as an offset carrying its own uncertainty, instead of being
divided out as a point estimate.

It is wired in as a cross-check, not as the default engine, for three
reasons measured on this project's own data:

1. Its central assumption is that the barcodes of a construct are
   interchangeable replicates sharing a single transcription rate -- the
   vignette puts barcode in the DNA design only, and warns that modelling
   it on the RNA side produces per-barcode rates and inflates comparative
   results. Here the per-barcode offset reproduces between biological
   replicates at r = 0.91-0.93 and survives subtracting DNA abundance, so
   it is a fixed effect the model has no term for and would absorb into
   its dispersion parameter as if it were noise.
2. Its advantage comes from barcode multiplicity, demonstrated at 90-100
   barcodes. At the 4-5 barcodes and deep counts of this project the
   original paper's own benchmark reports the model-based estimate
   performing no better than ratio estimates.
3. It needs rectangular matrices, which fights the pipeline's policy of
   flagging low-depth barcodes rather than dropping them. Flagged barcodes
   are zero-filled here, and that is reported.

Where it is genuinely better is a treatment-versus-vehicle comparison: its
control-based correction removes a systemic shift between arms that
library-size normalisation leaves behind.

Nothing here is imported unless used, and every entry point degrades to a
clear message when R or the package is absent.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

RUNNER = Path(__file__).resolve().parent.parent / "R" / "mpranalyze_runner.R"


@dataclass
class Availability:
    ok: bool
    message: str
    rscript: str | None = None


def check_available() -> Availability:
    """Is there an R with MPRAnalyze installed?"""
    rscript = shutil.which("Rscript")
    if rscript is None:
        return Availability(False, (
            "**MPRAnalyze is not available** — no `Rscript` on PATH. "
            "Everything else in this notebook works without it. To enable "
            "it, install R and then, in R:\n\n"
            "```r\n"
            'if (!requireNamespace("BiocManager")) install.packages("BiocManager")\n'
            'BiocManager::install("MPRAnalyze")\n'
            "```"))
    if not RUNNER.exists():
        return Availability(False, (
            f"**MPRAnalyze runner not found** at `{RUNNER}`. It ships with "
            f"the repository; this looks like a partial install."))
    probe = subprocess.run(
        [rscript, "-e",
         'cat(requireNamespace("MPRAnalyze", quietly=TRUE))'],
        capture_output=True, text=True, timeout=120, check=False)
    if "TRUE" not in probe.stdout:
        return Availability(False, (
            "**R is installed but MPRAnalyze is not.** In R:\n\n"
            "```r\n"
            'if (!requireNamespace("BiocManager")) install.packages("BiocManager")\n'
            'BiocManager::install("MPRAnalyze")\n'
            "```"), rscript)
    return Availability(True, "**MPRAnalyze is available.** This runs the "
                              "gamma-Poisson model on the same counts and "
                              "reports its answer beside the permutation "
                              "test.", rscript)


def _matrices(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame,
                                         pd.DataFrame, int]:
    """Reshape long activity rows into the rectangular matrices R expects.

    Rows are plasmids, columns are (barcode, biorep, condition)
    observations. MPRAnalyze requires every sequence to have the same
    number of columns, so plasmids missing an observation are zero-filled;
    the count of filled cells is returned so the caller can report it.
    """
    d = df.copy()
    d["condition"] = d.get("condition", d.get("treatment", "")).astype(str)
    d.loc[d.condition == "", "condition"] = "base"
    # Barcode position within its plasmid, so columns line up across
    # plasmids that use different barcode sequences.
    d["bc_slot"] = (d.groupby(["plasmid_id", "biorep", "condition"])
                    .cumcount().astype(str))
    d["obs"] = ("bc" + d.bc_slot + "_br" + d.biorep.astype(str)
                + "_" + d.condition)

    dna = d.pivot_table(index="plasmid_id", columns="obs", values="dna_count",
                        aggfunc="sum")
    rna = d.pivot_table(index="plasmid_id", columns="obs", values="rna_count",
                        aggfunc="sum")
    cols = sorted(set(dna.columns) | set(rna.columns))
    dna = dna.reindex(columns=cols)
    rna = rna.reindex(columns=cols)
    n_filled = int(dna.isna().sum().sum() + rna.isna().sum().sum())
    dna = dna.fillna(0).astype(int)
    rna = rna.fillna(0).astype(int)

    annot = pd.DataFrame({
        "obs": cols,
        "barcode": [c.split("_")[0] for c in cols],
        "batch": [c.split("_")[1] for c in cols],
        "condition": [c.split("_", 2)[2] for c in cols],
    })
    return dna, rna, annot, n_filled


def run(df: pd.DataFrame, controls: list[str], mode: str = "quantification",
        workdir: str | Path | None = None,
        timeout: int = 1800) -> pd.DataFrame | None:
    """Run MPRAnalyze over an activity frame. Returns its result table.

    `controls` lists the plasmid_ids that are negative controls; MPRAnalyze
    uses them to define its null and to correct systemic bias, so an
    inverted control corrupts its null rather than tripping a guard. Check
    the controls before trusting the output.
    """
    status = check_available()
    if not status.ok:
        print(status.message.replace("**", ""))
        return None

    work = Path(workdir or tempfile.mkdtemp(prefix="mpranalyze-"))
    work.mkdir(parents=True, exist_ok=True)

    dna, rna, annot, n_filled = _matrices(df)
    if n_filled:
        print(f"  note: zero-filled {n_filled} missing observation(s) to make "
              f"the matrices rectangular, which MPRAnalyze requires. Those "
              f"cells are flagged or absent barcodes, not measured zeros.")

    present = set(df.plasmid_id)
    missing_controls = [c for c in controls if c not in present]
    if missing_controls:
        print(f"  note: control plasmid(s) {missing_controls} are not in this "
              f"selection and were ignored")
    ctrl = pd.DataFrame({
        "plasmid_id": dna.index,
        "is_control": [p in set(controls) for p in dna.index],
    })
    if not ctrl.is_control.any():
        print("  warning: no negative controls in this selection. "
              "MPRAnalyze's quantification null is defined by the controls, "
              "so its p-values will not be meaningful.")

    dna.to_csv(work / "dna_counts.tsv", sep="\t")
    rna.to_csv(work / "rna_counts.tsv", sep="\t")
    annot.to_csv(work / "col_annot.tsv", sep="\t", index=False)
    ctrl.to_csv(work / "controls.tsv", sep="\t", index=False)

    proc = subprocess.run([status.rscript, str(RUNNER), str(work), mode],
                          capture_output=True, text=True, timeout=timeout,
                          check=False)
    if proc.stdout.strip():
        print(proc.stdout.strip())
    err_file = work / "error.txt"
    if proc.returncode != 0 or not (work / "result.tsv").exists():
        detail = err_file.read_text().strip() if err_file.exists() \
            else (proc.stderr.strip() or "no error message")
        print(f"  MPRAnalyze did not produce a result:\n{detail}")
        return None

    return pd.read_csv(work / "result.tsv", sep="\t")


def compare_groups(group_a: pd.DataFrame, group_b: pd.DataFrame | None,
                   label_a: str = "A", label_b: str = "B",
                   controls: list[str] | None = None) -> pd.DataFrame | None:
    """Cross-check one interactive comparison.

    Which framework applies depends on what the two groups are, and the two
    cases are not interchangeable:

    Same sequences, different conditions (a drug arm against its vehicle)
        The comparative framework, which is the case MPRAnalyze handles
        better than a ratio test, because its control-based correction
        removes a systemic shift between arms.

    Different sequences (a candidate against a reference construct)
        Not a comparative question. Each sequence is measured once, so a
        condition factor would produce a matrix that is half structural
        zeros and a "differential" test with nothing to difference. This
        runs quantification over the union instead and returns one
        transcription rate per sequence, which is the quantity to compare.
    """
    if group_b is None or group_b.empty:
        frame = group_a.copy()
        frame["condition"] = "base"
        mode = "quantification"
    else:
        a, b = group_a.copy(), group_b.copy()
        shared = set(a.plasmid_id) & set(b.plasmid_id)
        a_only = set(a.plasmid_id) - shared
        b_only = set(b.plasmid_id) - shared
        same_sequences = bool(shared) and not a_only and not b_only

        if same_sequences:
            a["condition"] = "A"
            b["condition"] = "B"
            frame = pd.concat([a, b], ignore_index=True)
            mode = "comparative"
        else:
            frame = pd.concat([a, b], ignore_index=True)
            frame["condition"] = "base"
            mode = "quantification"
            print(f"  '{label_a}' and '{label_b}' are different sequences "
                  f"({len(a_only)} and {len(b_only)} plasmids unique to each), "
                  f"so this is not a comparative design. Running "
                  f"quantification over both and returning one transcription "
                  f"rate per plasmid; compare those rates between the groups "
                  f"rather than reading a differential p-value.")

    if controls is None:
        # Anything labelled or annotated as a control in the selection.
        mask = pd.Series(False, index=frame.index)
        for col in ("label", "role", "cre"):
            if col in frame.columns:
                mask |= frame[col].astype(str).str.contains(
                    "control|noTFBS", case=False, na=False)
        controls = sorted(frame.loc[mask, "plasmid_id"].unique())

    print(f"  MPRAnalyze {mode}: {label_a}"
          + (f" vs {label_b}" if mode == "comparative" else "")
          + f", {frame.plasmid_id.nunique()} plasmid(s), "
          f"{len(controls)} control(s)")
    out = run(frame, controls, mode)
    if out is None:
        return None

    pcol = next((c for c in ("pval", "pvalue", "p.value", "P.Value")
                 if c in out.columns), None)
    if pcol:
        from . import stats as st
        out["q_bh"] = st.benjamini_hochberg(out[pcol].to_numpy())

    # Label each row with the side it came from, so a quantification run
    # over two groups is still readable as a comparison.
    if mode == "quantification" and group_b is not None and not group_b.empty:
        side = {p: label_a for p in group_a.plasmid_id.unique()}
        side.update({p: label_b for p in group_b.plasmid_id.unique()})
        if "plasmid_id" in out.columns:
            out.insert(1, "group", out.plasmid_id.map(side).fillna(""))
    return out
