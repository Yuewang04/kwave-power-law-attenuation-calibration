"""Minimalist Nature style calibrated at true 7.8-in width so fonts stay optically large on GitHub & PDF."""
from __future__ import annotations

import os
from typing import Sequence

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

NATURE = {
    "ink": "#0F172A",
    "axis": "#1E293B",
    "tick": "#334155",
    "muted": "#64748B",
    "guide": "#CBD5E1",
    "hairline": "#F1F5F9",
    "navy": "#1E3A8A",
    "teal": "#0F766E",
    "crimson": "#BE123C",
    "amber": "#B45309",
    "violet": "#5B21B6",
    "cobalt": "#1D4ED8",
    "slate": "#475569",
    "rose_bg": "#FFE4E6",
    "teal_bg": "#CCFBF1",
}

FREQ_SEQ = [
    "#1E3A8A",
    "#1D4ED8",
    "#0F766E",
    "#15803D",
    "#B45309",
    "#C2410C",
    "#BE123C",
]


def apply_nature_style() -> None:
    mpl.rcParams.update({
        "figure.dpi": 180,
        "savefig.dpi": 360,
        "savefig.facecolor": "white",
        "savefig.edgecolor": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.family": "sans-serif",
        "font.sans-serif": ["Inter", "DejaVu Sans", "Arial"],
        "mathtext.fontset": "stixsans",
        "axes.edgecolor": NATURE["axis"],
        "axes.linewidth": 0.95,
        "axes.labelsize": 11.8,
        "axes.labelweight": "medium",
        "axes.labelcolor": NATURE["ink"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "xtick.labelsize": 10.5,
        "ytick.labelsize": 10.5,
        "xtick.color": NATURE["tick"],
        "ytick.color": NATURE["tick"],
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3.8,
        "ytick.major.size": 3.8,
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "legend.frameon": False,
        "legend.fontsize": 10.0,
        "lines.linewidth": 1.85,
        "lines.markersize": 6.2,
    })


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.20, y: float = 1.05) -> None:
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=15.5,
        fontweight="bold",
        color=NATURE["ink"],
        va="bottom",
        ha="left",
    )


def resolve_vertical_positions(y_targets: Sequence[float], min_gap: float) -> np.ndarray:
    if len(y_targets) <= 1:
        return np.array(y_targets, dtype=float)
    order = np.argsort(y_targets)
    sorted_y = np.array(y_targets, dtype=float)[order]
    for _ in range(120):
        changed = False
        for i in range(len(sorted_y) - 1):
            gap = sorted_y[i + 1] - sorted_y[i]
            if gap < min_gap:
                shift = 0.5 * (min_gap - gap)
                sorted_y[i] -= shift
                sorted_y[i + 1] += shift
                changed = True
        if not changed:
            break
    out = np.empty_like(sorted_y)
    out[order] = sorted_y
    return out


def save_nature_fig(fig: plt.Figure, path: str, pad: float = 0.10) -> str:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    fig.savefig(path, dpi=360, bbox_inches="tight", pad_inches=pad)
    plt.close(fig)
    return os.path.abspath(path)
