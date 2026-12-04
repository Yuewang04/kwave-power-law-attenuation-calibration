"""Regenerate the 3 near-y=1 multi-frequency supplementary figures in unified large-font Nature style."""
from __future__ import annotations

import json
import math
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(THIS_DIR)
if THIS_DIR not in sys.path:
    sys.path.insert(0, THIS_DIR)

import constants as C
from plot_style import FREQ_SEQ, NATURE as N, apply_nature_style, resolve_vertical_positions, save_nature_fig


def _load(results_dir: str, name: str):
    with open(os.path.join(results_dir, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def make_fixed_500khz(sing_scan: list) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    y_L = np.linspace(0.88, 0.9855, 220)
    y_R = np.linspace(1.004, 1.16, 220)

    def _br(arr):
        sc, k0 = [], []
        for yv in arr:
            cf = C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, float(yv), 0.5)
            asc, _ = C.treeby_self_consistent_dispersion(0.5, cf, float(yv), 3100.0)
            ak0 = C.treeby_actual_attenuation_db_cm(0.5, cf, float(yv), 3100.0)
            sc.append(100.0 * (asc - C.target_dB_cm_at_f0) / C.target_dB_cm_at_f0 if math.isfinite(asc) else np.nan)
            k0.append(100.0 * (ak0 - C.target_dB_cm_at_f0) / C.target_dB_cm_at_f0 if math.isfinite(ak0) else np.nan)
        return np.array(sc), np.array(k0)

    sc_L, k0_L = _br(y_L)
    sc_R, k0_R = _br(y_R)
    sub = [r for r in sing_scan if 0.88 <= float(r["y"]) <= 1.16 and r["field_status"] == "stable"]
    sub_L = [r for r in sub if float(r["y"]) < 1.0 and (r.get("fit_R2") or 0) >= 0.99]
    sub_R = [r for r in sub if float(r["y"]) > 1.0 and (r.get("fit_R2") or 0) >= 0.99]
    sub_df = [r for r in sub if (r.get("fit_R2") or 0) < 0.99]

    ax.axvspan(0.9866, 1.000, color=N["rose_bg"], alpha=0.92, zorder=0)
    ax.axvline(1.000, color=N["crimson"], linestyle="--", linewidth=0.9)
    ax.axhline(0.0, color=N["guide"], linewidth=0.85)
    ax.plot(y_L, k0_L, color=N["muted"], linestyle="--", linewidth=1.25, label=r"$k_0$ PDE")
    ax.plot(y_R, k0_R, color=N["muted"], linestyle="--", linewidth=1.25)
    ax.plot(y_L, sc_L, color=N["navy"], linewidth=1.9, label="Exact PDE")
    ax.plot(y_R, sc_R, color=N["navy"], linewidth=1.9)
    ax.scatter([float(r["y"]) for r in sub_L + sub_R], [float(r["relative_error_percent"]) for r in sub_L + sub_R],
               s=42, color=N["crimson"], edgecolors="white", linewidths=0.85, zorder=5, label="k-Wave")
    if sub_df:
        ax.scatter([float(sub_df[0]["y"])], [float(sub_df[0]["relative_error_percent"])],
                   s=48, facecolors="white", edgecolors=N["slate"], linewidths=1.4, zorder=6, label="Floor ($0.984$)")

    ax.annotate("$+190.5\\%$", xy=(0.98, 190.45), xytext=(0.888, 165.0), fontsize=10.0, color=N["navy"], fontweight="semibold",
                arrowprops=dict(arrowstyle="-", lw=0.85, color=N["navy"]))
    ax.annotate("$-57.4\\%$", xy=(1.01, -57.37), xytext=(1.055, -68.0), fontsize=10.0, color=N["crimson"], fontweight="semibold",
                arrowprops=dict(arrowstyle="-", lw=0.85, color=N["crimson"]))
    ax.set_xlim(0.88, 1.16)
    ax.set_ylim(-85, 238)
    ax.set_xlabel(r"Power-law exponent $y$")
    ax.set_ylabel(r"Error at $500\ \mathrm{kHz}$ (%)")
    ax.legend(loc="upper right", fontsize=9.3, handlelength=1.2, labelspacing=0.20)
    return fig


def make_other_frequencies(results_dir: str, n_sweep: list) -> plt.Figure:
    fig, ax_d = plt.subplots(figsize=(5.0, 3.6))
    by_y = {round(float(item["n"]), 3): item for item in n_sweep if "frequency_sweep" in item}
    all_y = {
        **by_y,
        0.98: _load(results_dir, "near_y_frequency_y0p98.json"),
        1.01: _load(results_dir, "near_y_frequency_y1p01.json"),
        1.02: _load(results_dir, "near_y_frequency_y1p02.json"),
    }
    ax_d.axvspan(0.9866, 1.000, color=N["rose_bg"], alpha=0.9, zorder=0)
    ax_d.axvline(1.000, color=N["crimson"], linestyle="--", linewidth=0.9)
    ax_d.axhline(0.0, color=N["guide"], linewidth=0.85)

    for f_i, fm in enumerate([0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]):
        col = FREQ_SEQ[f_i]
        lw = 2.1 if abs(fm - 0.5) < 1e-6 else 1.3
        for pts in ([0.90, 0.98], [1.01, 1.02, 1.05, 1.10]):
            ys_o, es_o = [], []
            for yv in pts:
                m = [r for r in all_y[yv]["frequency_sweep"] if abs(float(r["frequency_MHz"]) - fm) < 1e-6]
                if m and m[0].get("field_status") == "stable":
                    ys_o.append(yv)
                    es_o.append(float(m[0]["relative_error_percent"]))
            lbl = f"${fm:.1f}\\ \\mathrm{{MHz}}$" if pts[0] < 1.0 and fm in (0.2, 0.5, 1.0) else None
            ax_d.plot(ys_o, es_o, color=col, linewidth=lw, alpha=0.88, label=lbl)
            ax_d.scatter(ys_o, es_o, s=30, color=col, edgecolors="white", linewidths=0.65, zorder=4)

    ax_d.annotate("0.2–1.0 MHz\ncollapse\n($\\omega^{y-1}\\approx 1$)", xy=(1.012, -52.0), xytext=(1.018, 42.0),
                  fontsize=9.8, color=N["ink"], fontweight="semibold", arrowprops=dict(arrowstyle="->", lw=0.95, color=N["navy"]))
    ax_d.set_xlim(0.89, 1.12)
    ax_d.set_ylim(-75, 232)
    ax_d.set_xlabel(r"Power-law exponent $y$")
    ax_d.set_ylabel(r"Relative error vs $\alpha_{\mathrm{lit}} f$ (%)")
    ax_d.legend(loc="upper right", fontsize=9.4, handlelength=1.2)
    return fig


def make_near_y1_freq_error(results_dir: str) -> plt.Figure:
    fig, ax_b = plt.subplots(figsize=(5.2, 3.6))
    specs = [
        ("near_y_frequency_y0p98.json", 0.98, False, N["crimson"], "o", "$y=0.98$"),
        ("y1_no_dispersion_fullband.json", 1.00, True, N["teal"], "*", "$y=1.00$"),
        ("near_y_frequency_y1p02.json", 1.02, False, N["amber"], "s", "$y=1.02$"),
        ("near_y_frequency_y1p01.json", 1.01, False, N["navy"], "D", "$y=1.01$"),
    ]
    f_dense = np.linspace(0.20, 1.00, 120)
    ax_b.plot([0.18, 1.00], [0.0, 0.0], color=N["guide"], linewidth=0.85, zorder=1)

    end_b = []
    for fname, yv, no_disp, col, mk, _ in specs:
        d = _load(results_dir, fname)
        fs = np.array([float(r["frequency_MHz"]) for r in d["frequency_sweep"]])
        errs = np.array([float(r["relative_error_percent"]) for r in d["frequency_sweep"]])
        if not no_disp:
            cf = C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, yv, 0.5)
            pde_c = [100.0 * (C.treeby_self_consistent_dispersion(float(fm), cf, yv, 3100.0)[0] - C.alpha_lit_dB_cm_MHz * float(fm)) / (C.alpha_lit_dB_cm_MHz * float(fm)) for fm in f_dense]
            ax_b.plot(f_dense, pde_c, linestyle="--", linewidth=1.2, color=col, alpha=0.55)
        ax_b.plot(fs, errs, color=col, linewidth=1.8)
        sz = 88 if mk == "*" else 40
        ax_b.scatter(fs, errs, s=sz, marker=mk, color=col, edgecolors="white" if mk != "*" else "none", linewidths=0.8, zorder=4)
        end_b.append(float(errs[-1]))

    adj_b = resolve_vertical_positions(end_b, min_gap=32.0)
    for (_, _, _, col, _, lbl), _, py in zip(specs, end_b, adj_b):
        ax_b.text(1.03, py, lbl, fontsize=10.0, color=col, fontweight="semibold", va="center", ha="left")

    ax_b.plot([], [], color=N["ink"], linewidth=1.8, label="k-Wave")
    ax_b.plot([], [], color=N["ink"], linewidth=1.2, linestyle="--", label="Exact PDE")
    ax_b.legend(loc="center left", bbox_to_anchor=(0.02, 0.44), fontsize=9.4, handlelength=1.2)
    ax_b.set_xlim(0.18, 1.25)
    ax_b.set_ylim(-76, 225)
    ax_b.set_xlabel(r"Frequency $f$ ($\mathrm{MHz}$)")
    ax_b.set_ylabel(r"Relative error (%)")
    return fig


def main() -> None:
    apply_nature_style()
    results_dir = os.path.join(REPO_ROOT, "results")
    figures_dir = os.path.join(REPO_ROOT, "figures")
    sing_scan = _load(results_dir, "singularity_scan.json")
    n_sweep = _load(results_dir, "results_n_sweep.json")
    for name, fig in [
        ("fixed_500khz_error_vs_y.png", make_fixed_500khz(sing_scan)),
        ("other_frequencies_error_vs_y.png", make_other_frequencies(results_dir, n_sweep)),
        ("near_y1_frequency_error.png", make_near_y1_freq_error(results_dir)),
    ]:
        print("Wrote", save_nature_fig(fig, os.path.join(figures_dir, name)))


if __name__ == "__main__":
    main()
