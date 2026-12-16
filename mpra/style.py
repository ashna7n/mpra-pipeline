"""Shared figure style, consolidated from 20_final_figures.py.

One place for fonts, colours and the save helper, so every panel the
pipeline produces looks like it came from the same pipeline.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
import matplotlib.colors as mc
import colorsys

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


CRE_COLOR = {
    "noTFBS": "#aaaaaa",
    "ePPIF": "#2166ac",
    "silencer": "#d6604d",
    "candidate_silencer": "#8073ac",
    "bg_enhancer": "#7fbc41",
    "Intron1_enh": "#6baed6",
    "Intron5_enh": "#9ecae1",
    "low_ac_enh": "#c6dbef",
    "concat_enh": "#08519c",
}

PROM_COLOR = {
    "PPIF": "#2166ac",
    "pFTH1": "#d6604d",
    "pZCCHC24": "#8073ac",
    "pEF": "#b35806",
    "minCMV": "#999999",
}

BR_COLOR = {1: "#1b7837", 2: "#762a83", 3: "#e08214"}

QUALITY_COLOR = {"pass": "#2166ac", "low_depth": "#d6604d"}

STAR_TIERS = ((1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (0.05, "*"))


def set_style(cfg=None) -> None:
    fonts = (cfg.figures["font_family"] if cfg else
             ["Aptos Light", "Aptos", "Arial", "Helvetica", "DejaVu Sans"])
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": fonts,
        "pdf.fonttype": 42,          # editable text in Illustrator
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.frameon": False,
        "figure.dpi": 110,
    })


def lighten(color: str, factor: float = 0.35):
    r, g, b = mc.to_rgb(color)
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(h, min(1.0, l + factor), s)


def promoter_color(name: str) -> str:
    return PROM_COLOR.get(name, "#777777")


def cre_color(name: str) -> str:
    return CRE_COLOR.get(name, "#777777")


def save(fig, cfg, name: str) -> list[str]:
    """Write a figure in every configured format and close it."""
    out = []
    for fmt in cfg.figures["formats"]:
        path = Path(cfg.figure_dir()) / f"{name}.{fmt}"
        fig.savefig(path, dpi=cfg.figures["dpi"], bbox_inches="tight")
        out.append(str(path))
    plt.close(fig)
    return out


def caption(fig, text: str) -> None:
    fig.text(0.01, -0.02, text, ha="left", va="top", fontsize=7, color="#444444")
