"""Stage 3 -- activity: pooled counts to per-barcode, per-biorep activity.

    A = log2(RNA_CPM + pseudocount) - log2(DNA_CPM + pseudocount)

computed per barcode, per biological replicate, per treatment arm.

Three decisions worth stating plainly, because the legacy scripts disagreed
about them:

1. Technical replicates are pooled by SUMMING raw counts before any ratio is
   taken. Summing and averaging raw counts give identical CPM -- the mean
   divides numerator and denominator by the same k -- so the two legacy
   conventions were never actually in conflict. What would matter, and what
   this pipeline never does, is averaging log-ratios across technical
   replicates.

2. The pseudocount is a zero-guard, not a normalisation. At the observed
   depths it shifts a typical barcode by ~0.03%.

3. Depth floors FLAG barcodes; they do not silently drop them. Every barcode
   carries a `quality` column and a `quality_reason`, and each analysis
   chooses which classes to admit. This matters because the dominant
   depth problem in this data is on the RNA side (a spiked control with
   pooled RNA counts of 1 and 4 against DNA counts in the thousands) and no
   DNA-only floor catches it.

R is the same element's A minus its matched reference's A, matched within
whatever keys the config declares (promoter, biorep, treatment). R cancels
the CPM denominator entirely, so it is the only quantity that is comparable
across runs with different pool composition.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .config import RunConfig
from .io import barcode_table, load_count_matrix, load_samples


def pool_technical_replicates(matrix: pd.DataFrame, samples: pd.DataFrame,
                              how: str = "sum") -> pd.DataFrame:
    """Collapse libraries to one column per (assay, biorep, treatment).

    Columns of the result are a MultiIndex (assay, biorep, treatment).
    """
    groups = samples.groupby(["assay", "biorep", "treatment"]).sample_id.apply(list)
    cols = {}
    for key, ids in groups.items():
        present = [i for i in ids if i in matrix.columns]
        if not present:
            continue
        block = matrix[present]
        cols[key] = block.sum(axis=1) if how == "sum" else block.mean(axis=1)
    out = pd.DataFrame(cols)
    out.columns = pd.MultiIndex.from_tuples(out.columns,
                                            names=["assay", "biorep", "treatment"])
    return out


def cpm(counts: pd.Series, denominator_ids: pd.Index | None = None) -> pd.Series:
    """Counts per million over an explicit denominator set.

    The denominator is which barcodes count towards the library total, not
    which barcodes get a value. Restricting it to a set of controls shared
    between runs is what makes absolute activity comparable across runs whose
    pools differ in composition.
    """
    total = counts.loc[counts.index.intersection(denominator_ids)].sum() \
        if denominator_ids is not None else counts.sum()
    if total == 0:
        return pd.Series(0.0, index=counts.index)
    return counts / total * 1_000_000


def _quality(dna: pd.Series, rna: pd.Series, min_dna: int, min_rna: int):
    """Return (quality class, reason) Series. Flags only, nothing is dropped."""
    low_dna = dna < min_dna
    low_rna = rna < min_rna
    quality = pd.Series("pass", index=dna.index, dtype=object)
    reason = pd.Series("", index=dna.index, dtype=object)
    quality[low_dna | low_rna] = "low_depth"
    reason[low_dna & ~low_rna] = "dna_below_floor"
    reason[low_rna & ~low_dna] = "rna_below_floor"
    reason[low_dna & low_rna] = "dna_and_rna_below_floor"
    return quality, reason


def compute(cfg: RunConfig, matrix: pd.DataFrame | None = None) -> pd.DataFrame:
    """Build the run's long-format activity table."""
    samples = load_samples(cfg)
    if matrix is None:
        matrix = load_count_matrix(cfg, samples)
    ann = barcode_table(cfg)

    acfg = cfg.activity
    pooled = pool_technical_replicates(matrix, samples,
                                       acfg["pool_technical_replicates"])
    pseudo = float(acfg["pseudocount"])

    # Denominator sets. "full" is every barcode observed in this run's own
    # count files; "shared" is the subset tagged as spiked-in from another
    # run, which is what makes cross-run comparison meaningful.
    denominators: dict[str, pd.Index] = {"full": matrix.index}
    tag = acfg["shared_source_tag"]
    if "shared" in acfg["cpm_denominators"]:
        shared = ann.index[ann.get("source", pd.Series(dtype=str)) == tag]
        if len(shared) == 0:
            print(f"  note: no barcodes with source == {tag!r}; "
                  f"A_shared will be empty")
        denominators["shared"] = shared

    keys = sorted({(b, t) for a, b, t in pooled.columns})
    frames = []
    for biorep, treatment in keys:
        try:
            dna = pooled[("DNA", biorep, treatment)]
            rna = pooled[("RNA", biorep, treatment)]
        except KeyError:
            print(f"  warning: biorep {biorep} treatment {treatment!r} is missing "
                  f"a DNA or RNA library; skipped")
            continue

        quality, reason = _quality(dna, rna, cfg.qc["min_dna_count"],
                                   cfg.qc["min_rna_count"])
        block = pd.DataFrame({
            "run_id": cfg.run_id,
            "barcode_id": dna.index,
            "biorep": biorep,
            "treatment": treatment,
            "dna_count": dna.values,
            "rna_count": rna.values,
            "quality": quality.values,
            "quality_reason": reason.values,
        })

        for name in acfg["cpm_denominators"]:
            ids = denominators.get(name)
            if ids is None or len(ids) == 0:
                block[f"A_{name}"] = np.nan
                continue
            d = cpm(dna, ids)
            r = cpm(rna, ids)
            a = np.log2(r + pseudo) - np.log2(d + pseudo)
            # A value is only defined for barcodes inside the denominator set.
            a[~a.index.isin(ids)] = np.nan
            block[f"dna_cpm_{name}"] = d.values
            block[f"rna_cpm_{name}"] = r.values
            block[f"A_{name}"] = a.values

        frames.append(block)

    if not frames:
        raise RuntimeError("no (biorep, treatment) group had both DNA and RNA")

    df = pd.concat(frames, ignore_index=True)
    meta = ann.reset_index()[[c for c in ("barcode_id", "plasmid_id", "promoter",
                                          "cre", "role", "source")
                              if c in ann.reset_index().columns]]
    df = df.merge(meta, on="barcode_id", how="left")
    for col in ("plasmid_id", "promoter", "cre", "role"):
        if col in df.columns:
            df[col] = df[col].fillna("")

    df = add_reference_normalised(cfg, df)

    front = ["run_id", "barcode_id", "plasmid_id", "promoter", "cre", "role",
             "biorep", "treatment", "dna_count", "rna_count",
             "quality", "quality_reason"]
    rest = [c for c in df.columns if c not in front]
    return df[front + rest].sort_values(["plasmid_id", "barcode_id", "treatment",
                                         "biorep"]).reset_index(drop=True)


def add_reference_normalised(cfg: RunConfig, df: pd.DataFrame) -> pd.DataFrame:
    """Add R_<denominator> = A - matched reference A.

    Configured as, for example:

        [activity.reference]
        select   = { cre = "noTFBS" }
        match_on = ["promoter", "biorep", "treatment"]

    Only barcodes whose quality is 'pass' contribute to a reference mean --
    a baseline computed from a dead barcode would poison every element on
    that promoter.
    """
    spec = cfg.raw.get("activity", {}).get("reference")
    if not spec:
        return df

    select = spec.get("select", {})
    match_on = [k for k in spec.get("match_on", ["promoter", "biorep", "treatment"])
                if k in df.columns]

    mask = pd.Series(True, index=df.index)
    for col, want in select.items():
        if col not in df.columns:
            raise ValueError(f"activity.reference.select references unknown "
                             f"column {col!r}")
        wanted = want if isinstance(want, list) else [want]
        mask &= df[col].isin(wanted)
    ref_rows = df[mask & (df.quality == "pass")]
    if ref_rows.empty:
        print("  warning: activity.reference matched no passing barcodes; "
              "R columns not computed")
        return df

    for name in cfg.activity["cpm_denominators"]:
        col = f"A_{name}"
        if col not in df.columns:
            continue
        ref_mean = ref_rows.groupby(match_on, dropna=False)[col].mean()
        ref_mean.name = f"__ref_{name}"
        df = df.merge(ref_mean, left_on=match_on, right_index=True, how="left")
        df[f"R_{name}"] = df[col] - df[f"__ref_{name}"]
        df = df.drop(columns=[f"__ref_{name}"])
    return df


def summarise(df: pd.DataFrame, value: str = "A_full") -> pd.DataFrame:
    """One row per plasmid x treatment: mean, spread, n, quality counts."""
    g = df.groupby(["plasmid_id", "promoter", "cre", "role", "treatment"],
                   dropna=False)
    out = g.agg(
        n_barcode_biorep=(value, "size"),
        n_usable=(value, "count"),
        n_bioreps=("biorep", "nunique"),
        mean=(value, "mean"),
        sd=(value, "std"),
        min=(value, "min"),
        max=(value, "max"),
        n_low_depth=("quality", lambda s: (s != "pass").sum()),
    ).reset_index()
    out["barcode_log2_range"] = out["max"] - out["min"]
    return out.sort_values("mean")


def write(cfg: RunConfig, df: pd.DataFrame) -> dict[str, str]:
    """Persist the activity table and its per-plasmid summary."""
    value = cfg.stats["value_column"]
    paths = {
        "activity": cfg.out("activity.tsv"),
        "summary": cfg.out("activity_summary.tsv"),
    }
    df.to_csv(paths["activity"], sep="\t", index=False, float_format="%.6f")
    summarise(df, value).to_csv(paths["summary"], sep="\t", index=False,
                                float_format="%.6f")

    n_flagged = (df.quality != "pass").sum()
    print(f"  wrote {paths['activity']}  ({len(df):,} barcode x biorep rows)")
    if n_flagged:
        bad = df[df.quality != "pass"]
        print(f"  {n_flagged} row(s) flagged low_depth (flagged, not dropped):")
        for r in bad.itertuples():
            print(f"    {r.barcode_id:<16} BR{r.biorep} {r.treatment or '-':<8} "
                  f"DNA={r.dna_count:>8,} RNA={r.rna_count:>8,}  {r.quality_reason}")
    return {k: str(v) for k, v in paths.items()}
