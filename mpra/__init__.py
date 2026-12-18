"""A run-agnostic MPRA analysis pipeline.

Six stages, each runnable on its own:

    count     raw reads  -> per-barcode counts        (mpra.counting)
    qc        counts     -> quality tables + panels   (mpra.qc)
    activity  counts     -> per-barcode activity      (mpra.activity)
    stats     activity   -> contrast results          (mpra.contrasts)
    figures   everything -> publication panels        (mpra.figures)
    report    everything -> one markdown summary      (main.py)

Everything run-specific -- paths, sample layout, depth floors, the
statistical questions themselves -- lives in a TOML config. The code does
not know which experiment it is analysing.

    from mpra import load_config, activity, contrasts
    cfg = load_config("Experiments/MPRA_3/experiment.toml")
    act = activity.compute(cfg)
    res = contrasts.run(cfg, act)
"""

from .config import RunConfig, load_config, describe  # noqa: F401

__all__ = ["RunConfig", "load_config", "describe", "open_bundle",
           "io", "counting", "bundle", "qc", "activity", "stats", "contrasts",
           "synergy", "crossrun", "figures", "style", "report", "cli"]

__version__ = "1.1.0"


def open_bundle(path):
    """Load a run bundle. Imported lazily so `import mpra` stays cheap."""
    from .bundle import open_bundle as _open

    return _open(path)
