"""TOML loading, with a fallback for interpreters older than 3.11.

`tomllib` is stdlib from Python 3.11, which is also Snakemake 8's minimum,
so on Sherlock this is a plain stdlib import. The `tomli` fallback is only
for an older laptop interpreter; it is a pure-Python wheel, so installing
it never triggers a source build the way numpy would.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

try:
    import tomllib as _toml
except ModuleNotFoundError:  # pragma: no cover - older interpreters
    try:
        import tomli as _toml  # type: ignore
    except ModuleNotFoundError as exc:  # pragma: no cover
        raise ModuleNotFoundError(
            "Reading a TOML config needs Python 3.11+ (for tomllib) or the "
            "`tomli` package on older interpreters:  pip install tomli"
        ) from exc


def load(path: str | Path) -> dict[str, Any]:
    """Parse a TOML file, with the filename in any error."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"config not found: {path}")
    with open(path, "rb") as fh:
        try:
            return _toml.load(fh)
        except Exception as exc:  # noqa: BLE001 - re-raised with context
            raise ValueError(f"{path} is not valid TOML: {exc}") from exc
