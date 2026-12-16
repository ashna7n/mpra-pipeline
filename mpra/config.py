"""Run configuration.

Everything that differs between MPRA runs lives in a TOML file, so the code
itself is run-agnostic. TOML is parsed with the standard library's `tomllib`
(Python >= 3.11), deliberately avoiding a PyYAML dependency that the pixi
environment does not carry.

Relative paths inside a config are resolved against the config file's own
directory, so a config can be moved with its data and still work.
"""

from __future__ import annotations

try:
    import tomllib  # Python >= 3.11, which the pixi env provides
except ModuleNotFoundError:  # pragma: no cover - older interpreters
    try:
        import tomli as tomllib  # type: ignore
    except ModuleNotFoundError as exc:  # pragma: no cover
        raise ModuleNotFoundError(
            "Reading the run config needs tomllib (Python 3.11+) or the "
            "`tomli` package on older interpreters."
        ) from exc

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


# Defaults for every tunable. A run config overrides only what it needs to,
# which keeps the configs short and makes the pipeline-wide decisions visible
# in one place rather than scattered across eight scripts.
DEFAULTS: dict[str, dict[str, Any]] = {
    "counting": {
        # "strict" also requires the downstream constant anchor and drops
        # poly-G reads; "shawn_compat" reproduces the original matcha policy
        # (first 8bp, <=1 mismatch, unique nearest neighbour, no anchor check)
        # and exists only to validate a recount against published counts.
        "mode": "strict",
        "barcode_length": 8,
        "anchor": "CTAGAGT",
        "anchor_search_slack": 8,
        "polyg_frac": 0.875,
        "max_mismatches": 1,
        "seq_column": "barcode_seq",
    },
    "activity": {
        # Technical replicates are pooled by summing raw counts before any
        # ratio is taken. Note this is mathematically identical to averaging
        # raw counts, because CPM divides by the pooled total either way --
        # the distinction only matters if you average log-ratios, which this
        # pipeline never does.
        "pool_technical_replicates": "sum",
        # Numerical zero-guard, not a normalisation. At observed depths
        # (median pooled gDNA ~30k counts, typical CPM ~3000) a pseudocount
        # of 1 moves a typical barcode by ~0.03%.
        "pseudocount": 1.0,
        "cpm_denominators": ["full"],
        "shared_source_tag": "mpra1_spiked_control",
    },
    "qc": {
        # Depth floors FLAG barcodes, they do not drop them. Analyses choose
        # which quality classes to include via stats.quality_filter.
        "min_dna_count": 100,
        "min_rna_count": 100,
        "lcpm_min_count": 10,
        "jackpot_top_n": 10,
        "jackpot_warn_fraction": 0.36,
        # A construct whose barcodes span more than this in log2 activity is
        # flagged as heterogeneous (observed: pXSC277 spans 1.6 log2 with the
        # spread reproducing across both bioreps).
        "barcode_heterogeneity_log2_range": 1.0,
        "barcode_reproducibility_min_r": 0.7,
    },
    "stats": {
        # Permutation is the default because the within-construct residual
        # distribution is strongly non-normal (excess kurtosis 26 in MPRA-3,
        # 9.9 in MPRA-1) and no depth filter removes the tails: the spread is
        # a reproducible barcode effect, not sampling noise.
        "default_test": "permutation",
        "n_permutations": 20000,
        "permutation_seed": 0,
        "also_report": ["welch"],
        # t critical value, not 1.96. At n=5 the normal approximation
        # understates the interval by 42%, at n=10 by 15%.
        "ci_method": "t",
        "ci_level": 0.95,
        "alpha": 0.05,
        "fdr_method": "bh",
        # "family" corrects within each declared contrast family; "global"
        # corrects across every test in the run. Both columns are always
        # reported; this selects which one the call rule uses.
        "fdr_scope": "family",
        "require_biorep_sign_agreement": True,
        # Which quality classes enter the statistics. "pass" uses only
        # barcodes that cleared every depth floor; "all" uses everything.
        "quality_filter": "pass",
        "value_column": "A_full",
    },
    "figures": {
        "formats": ["png", "pdf"],
        "dpi": 200,
        "font_family": ["Aptos Light", "Aptos", "Arial", "Helvetica", "DejaVu Sans"],
    },
}


@dataclass
class RunConfig:
    """One sequencing run's configuration, with all paths already resolved."""

    run_id: str
    config_path: Path
    paths: dict[str, Path]
    counting: dict[str, Any]
    activity: dict[str, Any]
    qc: dict[str, Any]
    stats: dict[str, Any]
    figures: dict[str, Any]
    contrasts: list[dict[str, Any]] = field(default_factory=list)
    raw: dict[str, Any] = field(default_factory=dict)

    # -- convenience accessors -------------------------------------------
    @property
    def out_dir(self) -> Path:
        return self.paths["out_dir"]

    def out(self, *parts: str) -> Path:
        """Path inside this run's output directory, parents created."""
        p = self.out_dir.joinpath(*parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def figure_dir(self) -> Path:
        d = self.out_dir / "figures"
        d.mkdir(parents=True, exist_ok=True)
        return d


def _merge(default: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    out = dict(default)
    out.update(override or {})
    return out


def load_config(path: str | Path) -> RunConfig:
    """Read a run TOML and return a RunConfig with defaults filled in."""
    path = Path(path).expanduser().resolve()
    if not path.exists():
        raise FileNotFoundError(f"Run config not found: {path}")
    with open(path, "rb") as fh:
        raw = tomllib.load(fh)

    if "run_id" not in raw:
        raise ValueError(f"{path}: config must declare a top-level run_id")

    base = path.parent

    def resolve(value: str) -> Path:
        p = Path(value).expanduser()
        return p if p.is_absolute() else (base / p).resolve()

    paths_in = raw.get("paths", {})
    required = ["barcodes", "annotation", "samples", "out_dir"]
    missing = [k for k in required if k not in paths_in]
    if missing:
        raise ValueError(f"{path}: [paths] is missing required keys: {missing}")
    paths = {k: resolve(v) for k, v in paths_in.items()}
    paths["out_dir"].mkdir(parents=True, exist_ok=True)

    cfg = RunConfig(
        run_id=raw["run_id"],
        config_path=path,
        paths=paths,
        counting=_merge(DEFAULTS["counting"], raw.get("counting", {})),
        activity=_merge(DEFAULTS["activity"], raw.get("activity", {})),
        qc=_merge(DEFAULTS["qc"], raw.get("qc", {})),
        stats=_merge(DEFAULTS["stats"], raw.get("stats", {})),
        figures=_merge(DEFAULTS["figures"], raw.get("figures", {})),
        contrasts=raw.get("contrasts", []),
        raw=raw,
    )
    _validate(cfg)
    return cfg


def _validate(cfg: RunConfig) -> None:
    if cfg.counting["mode"] not in ("strict", "shawn_compat"):
        raise ValueError(f"counting.mode must be 'strict' or 'shawn_compat', "
                         f"got {cfg.counting['mode']!r}")
    if cfg.activity["pool_technical_replicates"] not in ("sum", "mean"):
        raise ValueError("activity.pool_technical_replicates must be 'sum' or 'mean'")
    if cfg.stats["fdr_scope"] not in ("family", "global"):
        raise ValueError("stats.fdr_scope must be 'family' or 'global'")
    if cfg.stats["quality_filter"] not in ("pass", "all"):
        raise ValueError("stats.quality_filter must be 'pass' or 'all'")
    if cfg.stats["ci_method"] not in ("t", "normal"):
        raise ValueError("stats.ci_method must be 't' or 'normal'")

    seen: set[str] = set()
    for i, c in enumerate(cfg.contrasts):
        for key in ("id", "kind"):
            if key not in c:
                raise ValueError(f"contrast #{i} is missing required key {key!r}")
        if c["id"] in seen:
            raise ValueError(f"duplicate contrast id {c['id']!r}")
        seen.add(c["id"])
        valid_kinds = {"two_sample", "paired", "one_sample", "anova"}
        if c["kind"] not in valid_kinds:
            raise ValueError(f"contrast {c['id']!r}: kind must be one of "
                             f"{sorted(valid_kinds)}, got {c['kind']!r}")


def describe(cfg: RunConfig) -> str:
    """Human-readable dump of the decisions this run will apply."""
    lines = [
        f"run_id              {cfg.run_id}",
        f"config              {cfg.config_path}",
        f"output              {cfg.out_dir}",
        "",
        "counting",
        f"  mode              {cfg.counting['mode']}",
        f"  barcode length    {cfg.counting['barcode_length']}",
        f"  anchor            {cfg.counting['anchor']}"
        f"{'  (not checked in shawn_compat)' if cfg.counting['mode'] != 'strict' else ''}",
        "",
        "activity",
        f"  techrep pooling   {cfg.activity['pool_technical_replicates']} of raw counts",
        f"  pseudocount       {cfg.activity['pseudocount']} (zero-guard)",
        f"  CPM denominators  {', '.join(cfg.activity['cpm_denominators'])}",
        "",
        "qc (flags, not exclusions)",
        f"  min DNA count     {cfg.qc['min_dna_count']}",
        f"  min RNA count     {cfg.qc['min_rna_count']}",
        f"  jackpot warn      top-{cfg.qc['jackpot_top_n']} share > "
        f"{cfg.qc['jackpot_warn_fraction']:.0%}",
        "",
        "stats",
        f"  default test      {cfg.stats['default_test']} "
        f"({cfg.stats['n_permutations']:,} permutations)",
        f"  also reported     {', '.join(cfg.stats['also_report']) or 'none'}",
        f"  CI                {cfg.stats['ci_level']:.0%} "
        f"({'t critical value' if cfg.stats['ci_method'] == 't' else 'normal approximation'})",
        f"  FDR               {cfg.stats['fdr_method']}, scope={cfg.stats['fdr_scope']}",
        f"  BR sign agreement {cfg.stats['require_biorep_sign_agreement']}",
        f"  barcodes used     {cfg.stats['quality_filter']}",
        f"  value column      {cfg.stats['value_column']}",
        "",
        f"contrasts           {len(cfg.contrasts)} declared: "
        f"{', '.join(c['id'] for c in cfg.contrasts) or 'none'}",
    ]
    return "\n".join(lines)
