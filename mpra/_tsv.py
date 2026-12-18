"""Stdlib-only table helpers for the cluster side.

Everything that runs on Sherlock imports from here instead of pandas.

The reason is not taste. A previous version of the lab's workflow read a
31-row samplesheet with pandas, which drags in numpy, and on an HPC login
node pip will try to build numpy from source and fail. Nothing the cluster
does needs a dataframe: it reads a samplesheet once, counts barcodes into
a dict, and writes a few TSVs. So `mpra.counting`, `mpra.config` and the
bundle writer are stdlib-only, and `tests/test_cluster_imports.py` fails
the build if pandas or numpy ever sneaks back in.

The analysis side -- notebooks, figures, statistics -- uses pandas freely.
It runs on a laptop or in molab, where installing it is not a problem.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Iterable, Sequence

Row = dict[str, str]


def read_rows(path: str | Path, delimiter: str | None = None) -> list[Row]:
    """Read a delimited table into a list of dicts, values as strings.

    The delimiter is sniffed from the header line rather than taken from
    the file extension: both runs in this project produce count files whose
    extension disagrees with their actual delimiter.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"table not found: {path}")
    with open(path, newline="") as fh:
        first = fh.readline()
        sep = delimiter or ("\t" if "\t" in first else ",")
        fh.seek(0)
        rows = [dict(r) for r in csv.DictReader(fh, delimiter=sep)]
    return rows


def require_columns(rows: Sequence[Row], required: Iterable[str],
                    source: str) -> None:
    """Fail with a message that names the file and what it actually has."""
    if not rows:
        raise ValueError(f"{source} has a header but no data rows")
    missing = [c for c in required if c not in rows[0]]
    if missing:
        raise ValueError(
            f"{source} is missing column(s) {missing}. "
            f"Found: {', '.join(rows[0])}")


def assert_unique(rows: Sequence[Row], column: str, source: str) -> None:
    values = [r[column] for r in rows if r.get(column)]
    seen: dict[str, int] = {}
    for v in values:
        seen[v] = seen.get(v, 0) + 1
    dupes = sorted(v for v, n in seen.items() if n > 1)
    if dupes:
        raise ValueError(
            f"{column} must be unique in {source}, but these repeat: {dupes}")


def write_rows(path: str | Path, rows: Sequence[Row],
               fieldnames: Sequence[str] | None = None,
               delimiter: str | None = None) -> Path:
    """Write a list of dicts as a TSV (or CSV, by extension)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if delimiter is None:
        delimiter = "," if path.suffix == ".csv" else "\t"
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fieldnames),
                           delimiter=delimiter, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return path


def write_matrix(path: str | Path, index_name: str, index: Sequence[str],
                 columns: Sequence[str],
                 values: dict[str, dict[str, Any]]) -> Path:
    """Write a rows x columns matrix. `values[column][row]`, 0 when absent."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([index_name, *columns])
        for key in index:
            w.writerow([key, *(values.get(c, {}).get(key, 0) for c in columns)])
    return path


def write_pairs(path: str | Path, pairs: Iterable[tuple[str, Any]]) -> Path:
    """Write a two-column key/value TSV with no header."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerows(pairs)
    return path


def column(rows: Sequence[Row], name: str) -> list[str]:
    return [r[name] for r in rows]


def to_int(value: str, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default
