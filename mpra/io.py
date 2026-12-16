"""Reading the run's reference tables and per-library count files.

The two runs in this project write counts with different extensions and
different delimiters, and the extension does not reliably indicate the
delimiter, so the delimiter is sniffed from the header line.
"""

from __future__ import annotations

import csv
import zipfile
from pathlib import Path

import pandas as pd

from .config import RunConfig


# ---------------------------------------------------------------- reference

def load_barcodes(cfg: RunConfig) -> pd.DataFrame:
    """One row per designed barcode.

    Required columns: barcode_id, plasmid_id, barcode_seq.
    Optional: source, barcode_seq_alt, native_barcode_id (the identifier this
    barcode carries in its own run's count files, when that differs from the
    pipeline-wide barcode_id).
    """
    df = pd.read_csv(cfg.paths["barcodes"], sep="\t", dtype=str).fillna("")
    required = {"barcode_id", "plasmid_id", "barcode_seq"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{cfg.paths['barcodes']}: missing columns {sorted(missing)}")

    # Accept the legacy column name from mpra3_analysis/config/barcodes.tsv.
    if "native_barcode_id" not in df.columns and "mpra1_native_barcode_id" in df.columns:
        df = df.rename(columns={"mpra1_native_barcode_id": "native_barcode_id"})
    if "native_barcode_id" not in df.columns:
        df["native_barcode_id"] = ""
    if "source" not in df.columns:
        df["source"] = cfg.run_id

    dupes = df.barcode_id[df.barcode_id.duplicated()].tolist()
    if dupes:
        raise ValueError(f"duplicate barcode_id values: {sorted(set(dupes))}")
    return df


def load_annotation(cfg: RunConfig) -> pd.DataFrame:
    """One row per plasmid: plasmid_id, promoter, cre, role, ..."""
    df = pd.read_csv(cfg.paths["annotation"], sep="\t", dtype=str).fillna("")
    if "plasmid_id" not in df.columns:
        # 23_biorep_by_promoter.py used an integer `plasmid` column that never
        # joined against the pXSC-style plasmid_id the config writes. Accept
        # the old name so a stale annotation file still loads.
        if "plasmid" in df.columns:
            df = df.rename(columns={"plasmid": "plasmid_id"})
        else:
            raise ValueError(f"{cfg.paths['annotation']}: no plasmid_id column")
    for col in ("promoter", "cre", "role"):
        if col not in df.columns:
            df[col] = ""
    return df


def load_samples(cfg: RunConfig) -> pd.DataFrame:
    """One row per sequenced library.

    Required columns: sample_id, assay (DNA/RNA), biorep, techrep, counts_file.
    Optional: treatment (drug arm), fastq_r1_glob.
    """
    df = pd.read_csv(cfg.paths["samples"], sep="\t")
    required = {"sample_id", "assay", "biorep", "techrep", "counts_file"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{cfg.paths['samples']}: missing columns {sorted(missing)}")
    df["assay"] = df["assay"].str.upper().replace({"GDNA": "DNA"})
    if not set(df.assay) <= {"DNA", "RNA"}:
        raise ValueError(f"assay column must be DNA or RNA, saw {sorted(set(df.assay))}")
    df["biorep"] = df["biorep"].astype(int)
    df["techrep"] = df["techrep"].astype(int)
    if "treatment" not in df.columns:
        df["treatment"] = ""
    df["treatment"] = df["treatment"].fillna("").astype(str)
    return df


def barcode_table(cfg: RunConfig) -> pd.DataFrame:
    """Barcodes joined to their plasmid annotation, indexed by barcode_id."""
    bc = load_barcodes(cfg)
    ann = load_annotation(cfg)
    keep = [c for c in ann.columns if c not in ("source", "n_barcodes")]
    out = bc.merge(ann[keep], on="plasmid_id", how="left", suffixes=("", "_ann"))
    for col in ("promoter", "cre", "role"):
        out[col] = out[col].fillna("")
    unannotated = out.plasmid_id[out.role == ""].nunique()
    if unannotated:
        print(f"  note: {unannotated} plasmid(s) have no annotation row; "
              f"their promoter/cre/role will be blank")
    return out.set_index("barcode_id")


# ------------------------------------------------------------------- counts

def read_counts(path: str | Path) -> pd.Series:
    """Read a single library's counts as a Series indexed by barcode_id.

    The delimiter is sniffed from the header rather than taken from the file
    extension: both runs produce files whose extension disagrees with their
    actual delimiter.
    """
    path = Path(path)
    with open(path) as fh:
        header = fh.readline()
    sep = "\t" if "\t" in header else ","
    df = pd.read_csv(path, sep=sep)
    if not {"barcode_id", "count"} <= set(df.columns):
        raise ValueError(f"{path}: expected columns barcode_id and count, "
                         f"found {list(df.columns)}")
    s = df.set_index("barcode_id")["count"].astype("int64")
    if s.index.duplicated().any():
        s = s.groupby(level=0).sum()
    return s


def load_count_matrix(cfg: RunConfig, samples: pd.DataFrame | None = None) -> pd.DataFrame:
    """Barcodes (rows) x libraries (columns) of raw counts.

    Column names are sample_id. Barcode ids are remapped from the run's native
    identifiers to the pipeline-wide barcode_id where the barcode table
    records a native_barcode_id, so runs that label the same physical barcode
    differently still line up.
    """
    samples = load_samples(cfg) if samples is None else samples
    counts_dir = cfg.paths.get("counts_dir", cfg.config_path.parent)

    bc = load_barcodes(cfg)
    remap = {n: b for n, b in zip(bc.native_barcode_id, bc.barcode_id) if n}

    cols = {}
    for s in samples.itertuples():
        path = Path(counts_dir) / s.counts_file
        if not path.exists():
            raise FileNotFoundError(
                f"Missing counts for sample {s.sample_id}: {path}\n"
                f"Run the 'count' step first, or fix paths.counts_dir."
            )
        series = read_counts(path)
        if remap:
            series = series.rename(index=lambda i: remap.get(i, i))
            series = series.groupby(level=0).sum()
        cols[s.sample_id] = series

    mat = pd.DataFrame(cols).fillna(0).astype("int64")
    mat.index.name = "barcode_id"
    return mat.sort_index()


def read_stats_files(cfg: RunConfig, samples: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per-library read-level counting statistics, if the counter wrote them.

    Returns an empty frame when no .stats.tsv files exist, so the read-level
    QC panel degrades gracefully on a run whose counts came from elsewhere.
    """
    samples = load_samples(cfg) if samples is None else samples
    counts_dir = Path(cfg.paths.get("counts_dir", cfg.config_path.parent))
    rows = []
    for s in samples.itertuples():
        stem = Path(s.counts_file).name
        for suffix in (".counts.tsv", "_counts.csv", ".counts.csv", ".tsv", ".csv"):
            if stem.endswith(suffix):
                stem = stem[: -len(suffix)]
                break
        for cand in (counts_dir / f"{stem}.stats.tsv", counts_dir / f"{stem}_stats.tsv"):
            if cand.exists():
                d = {"sample_id": s.sample_id, "assay": s.assay,
                     "biorep": s.biorep, "techrep": s.techrep,
                     "treatment": s.treatment}
                with open(cand) as fh:
                    for row in csv.reader(fh, delimiter="\t"):
                        if len(row) == 2:
                            d[row[0]] = int(row[1])
                rows.append(d)
                break
    return pd.DataFrame(rows)


# ------------------------------------------------------ minimal xlsx reader

def read_shared_strings(z: zipfile.ZipFile) -> list[str]:
    """Shared string table of an xlsx, without an external dependency."""
    import xml.etree.ElementTree as ET

    try:
        data = z.read("xl/sharedStrings.xml")
    except KeyError:
        return []
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    root = ET.fromstring(data)
    out = []
    for si in root.findall(f"{ns}si"):
        out.append("".join(t.text or "" for t in si.iter(f"{ns}t")))
    return out


def sheet_name_to_path(z: zipfile.ZipFile) -> list[tuple[str, str]]:
    """[(sheet name, path inside the archive)] in workbook order."""
    import xml.etree.ElementTree as ET

    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    target = {r.get("Id"): r.get("Target") for r in rels}
    out = []
    for sheet in wb.iter(f"{ns}sheet"):
        t = target[sheet.get(f"{rns}id")]
        out.append((sheet.get("name"), t if t.startswith("xl/") else f"xl/{t}"))
    return out


def rows_of_sheet(z: zipfile.ZipFile, path: str, shared: list[str]):
    """Yield each row of a sheet as a list of strings, blanks included."""
    import xml.etree.ElementTree as ET

    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    root = ET.fromstring(z.read(path))
    for row in root.iter(f"{ns}row"):
        cells: dict[int, str] = {}
        for c in row.findall(f"{ns}c"):
            ref = c.get("r") or ""
            letters = "".join(ch for ch in ref if ch.isalpha())
            col = 0
            for ch in letters:
                col = col * 26 + (ord(ch) - 64)
            v = c.find(f"{ns}v")
            text = ""
            if c.get("t") == "s" and v is not None:
                text = shared[int(v.text)]
            elif c.get("t") == "inlineStr":
                text = "".join(t.text or "" for t in c.iter(f"{ns}t"))
            elif v is not None:
                text = v.text or ""
            cells[col - 1] = text
        width = max(cells) + 1 if cells else 0
        yield [cells.get(i, "") for i in range(width)]
