"""Generate the 4 new v1.2.0 Nature Biomedical Engineering figures:
- fig0_graphical_abstract.png (PDE pole mechanism + cross-backend & multi-physics scorecard)
- fig11_transcranial_focusing_aberration.png (2-D heterogeneous transcranial focusing & 1-D slab Fabry-Perot sweep)
- fig12_broadband_pulse_and_causality.png (2-cycle broadband pulse KK causality & cycle-count operating envelope)
- fig13_multitissue_ct_voxel_stability.png (Multi-tissue global scalar alpha_power bias & CT diploe blow-up plane)
"""
from __future__ import annotations

import json
import math
import os
import sys

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(THIS_DIR)
if THIS_DIR not in sys.path:
    sys.path.insert(0, THIS_DIR)

import constants as C
from plot_style import NATURE as N, apply_nature_style, panel_tag, save_nature_fig


def _load(results_dir: str, name: str):
    with open(os.path.join(results_dir, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def make_fig0_graphical_abstract() -> plt.Figure:
    fig = plt.figure(figsize=(7.8, 3.68))
    gs = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.08, 1.0], wspace=0.58)

    # Panel a: Fractional-Laplacian pole at y = 1 vs dispersion-free anchor at y = 2
    ax_a = fig.add_subplot(gs[0, 0])
    y_left = np.linspace(0.86, 0.985, 140)
    y_right = np.linspace(1.008, 2.10, 220)

    def _ratios(y_arr: np.ndarray):
        cp_r, att_r = [], []
        for yv in y_arr:
            cf = C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, float(yv), 0.5)
            att_db, cp_ms = C.treeby_self_consistent_dispersion(0.5, cf, float(yv), 3100.0)
            cp_r.append(cp_ms / 3100.0 if math.isfinite(cp_ms) else np.nan)
            att_r.append(att_db / C.target_dB_cm_at_f0 if math.isfinite(att_db) else np.nan)
        return np.array(cp_r), np.array(att_r)

    cp_L, at_L = _ratios(y_left)
    cp_R, at_R = _ratios(y_right)

    ax_a.axvspan(0.9866, 1.000, color=N["rose_bg"], alpha=0.95, zorder=0)
    ax_a.axvspan(1.93, 2.07, color=N["teal_bg"], alpha=0.65, zorder=0)
    ax_a.axvline(1.000, color=N["crimson"], linestyle=":", linewidth=0.95, zorder=1)
    ax_a.axhline(1.000, color=N["guide"], linewidth=0.9, zorder=1)

    ax_a.plot(y_left, cp_L, color=N["navy"], linewidth=2.0, label=r"Phase speed $c_p / c_0$")
    ax_a.plot(y_right, cp_R, color=N["navy"], linewidth=2.0)
    ax_a.plot(y_left, at_L, color=N["crimson"], linestyle="--", linewidth=1.85, label=r"Atten. $\alpha / \alpha_{\mathrm{target}}$")
    ax_a.plot(y_right, at_R, color=N["crimson"], linestyle="--", linewidth=1.85)
    ax_a.scatter([2.0], [1.0], s=105, marker="*", color=N["teal"], zorder=6, label=r"Route A ($y=2$)")

    ax_a.annotate(
        "Blow-up\n($M\\leq 0$)",
        xy=(0.993, 1.98), xytext=(1.10, 1.96),
        fontsize=9.2, color=N["crimson"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["crimson"]),
    )
    ax_a.annotate(
        "Fast-wave trap\n($+55\\%\\ c_p$)",
        xy=(1.018, 1.46), xytext=(1.22, 1.38),
        fontsize=9.2, color=N["navy"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["navy"]),
    )
    ax_a.annotate(
        "Exact $c_0$ & $\\alpha(f_0)$\n($\\eta = 0$)",
        xy=(1.99, 0.96), xytext=(1.38, 0.26),
        fontsize=9.2, color=N["teal"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["teal"]),
    )

    ax_a.set_xlim(0.86, 2.12)
    ax_a.set_ylim(0.12, 3.16)
    ax_a.set_xlabel(r"Global exponent $y$")
    ax_a.set_ylabel(r"Normalized ratio at $f_0$")
    ax_a.legend(loc="upper right", bbox_to_anchor=(1.01, 1.00), fontsize=8.8, handlelength=1.25, labelspacing=0.18)
    panel_tag(ax_a, "a", x=-0.21, y=1.05)

    # Panel b: Practitioner Regime & Backend Scorecard
    ax_b = fig.add_subplot(gs[0, 1])
    rows = [
        r"Disp. $y\in[0.95,1)$",
        r"Disp. $y\in(1,1.3]$",
        r"fitPowerLawParams",
        r"Route B ($y=1$ CPU)",
        r"Route A ($y=2$ match)",
    ]
    cols = ["2-D\nfocus", "Short\npulse", "CT\ndiploë", "CUDA /\nPython"]
    grid_status = [
        [-1, -1, -1, -1],
        [-1, -1, -1, -1],
        [-1, -1, -1, -1],
        [ 1,  0,  1, -1],
        [ 1,  1,  1,  1],
    ]

    ax_b.axhspan(3.62, 4.38, color=N["teal_bg"], alpha=0.65, zorder=0)
    for r_idx in range(len(rows)):
        ax_b.axhline(r_idx, color=N["hairline"], linewidth=0.9, zorder=0)
        for c_idx in range(len(cols)):
            st = grid_status[r_idx][c_idx]
            if st == 1:
                ax_b.scatter([c_idx], [r_idx], s=105, marker="o", color=N["teal"], edgecolors="white", linewidths=1.0, zorder=4)
            elif st == 0:
                ax_b.scatter([c_idx], [r_idx], s=110, marker="^", color=N["amber"], edgecolors="white", linewidths=1.0, zorder=4)
            else:
                ax_b.scatter([c_idx], [r_idx], s=105, marker="X", color=N["crimson"], edgecolors="white", linewidths=0.9, zorder=4)

    ax_b.scatter([], [], s=75, marker="o", color=N["teal"], label="Safe (<3% err)")
    ax_b.scatter([], [], s=80, marker="^", color=N["amber"], label="No KK phase")
    ax_b.scatter([], [], s=75, marker="X", color=N["crimson"], label="Fail / blow-up")

    ax_b.set_xticks(range(len(cols)))
    ax_b.set_xticklabels(cols, fontsize=9.4)
    ax_b.set_yticks(range(len(rows)))
    ax_b.set_yticklabels(rows, fontsize=9.5)
    ax_b.set_xlim(-0.55, 3.55)
    ax_b.set_ylim(-0.55, 5.20)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.03), ncol=2, fontsize=8.6, handletextpad=0.3, columnspacing=0.8)
    panel_tag(ax_b, "b", x=-0.50, y=1.05)
    return fig


def make_fig11_transcranial_focusing(foc_data: dict) -> plt.Figure:
    fig = plt.figure(figsize=(7.8, 6.50))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.44, wspace=0.34)

    f2d = foc_data["focusing_2d"]
    z_crop = np.array(f2d["z_crop_mm"])
    x_crop = np.array(f2d["x_crop_mm"])
    skull_mask = np.array(f2d["skull_mask_crop"])
    tr_z = np.array(f2d["transducer_z_mm"])
    tr_x = np.array(f2d["transducer_x_mm"])
    z_ref_foc = float(f2d["cases"]["ref_y1_nodisp"]["z_focus_mm"])

    field_y2 = np.array(f2d["fields_2d_mpa"]["routeA_y2_matched"]).T
    field_fit = np.array(f2d["fields_2d_mpa"]["fit_ydes_1p00"]).T
    vmax = 1.18

    for idx, (ax_pos, fld, hdr, dz_txt) in enumerate([
        (gs[0, 0], field_y2, r"Route A: $f_0$-matched $y=2$", r"$\Delta z = +0.02\ \mathrm{mm},\ +1.7\%$"),
        (gs[0, 1], field_fit, r"fitPowerLawParams ($y_{\mathrm{des}}=1.00$)", r"$\Delta z = +2.00\ \mathrm{mm},\ -30.4\%$"),
    ]):
        ax = fig.add_subplot(ax_pos)
        jet256 = plt.get_cmap("jet", 256)
        im = ax.imshow(
            fld,
            extent=[z_crop[0], z_crop[-1], x_crop[0], x_crop[-1]],
            origin="lower",
            aspect="auto",
            cmap=jet256,
            vmin=0.0,
            vmax=vmax,
        )
        ax.contour(z_crop, x_crop, skull_mask.T, levels=[0.5], colors="black", linewidths=2.1, alpha=0.55)
        ax.contour(z_crop, x_crop, skull_mask.T, levels=[0.5], colors="white", linewidths=1.15, alpha=0.96)
        ax.plot(tr_z, tr_x, color="black", linewidth=3.0, alpha=0.55)
        ax.plot(tr_z, tr_x, color="white", linewidth=1.85)
        ax.plot([z_ref_foc], [0.0], marker="+", markersize=11.0, markeredgewidth=2.8, color="black", zorder=6)
        ax.plot([z_ref_foc], [0.0], marker="+", markersize=9.5, markeredgewidth=1.5, color="white", zorder=7)
        ax.set_xlim(8.0, 100.0)
        ax.set_ylim(-40.0, 40.0)
        ax.set_xlabel(r"Axial depth $z$ ($\mathrm{mm}$)")
        if idx == 0:
            ax.set_ylabel(r"Lateral $x$ ($\mathrm{mm}$)")
            panel_tag(ax, "a", x=-0.22, y=1.06)
        else:
            ax.set_ylabel("")
            panel_tag(ax, "b", x=-0.16, y=1.06)
            cax = ax.inset_axes([1.03, 0.06, 0.038, 0.88])
            cb = fig.colorbar(im, cax=cax)
            cb.ax.tick_params(labelsize=9.2)
            cb.set_label(r"$|p|$ ($\mathrm{MPa}$)", fontsize=10.2)
        ax.set_title(f"{hdr}\n({dz_txt})", fontsize=9.8, fontweight="semibold", color=N["ink"], pad=5)

    # Panel c: Post-skull axial beam profile |p(0, z)|
    ax_c = fig.add_subplot(gs[1, 0])
    z_all = np.array(f2d["z_mm"])
    m_post = (z_all >= 33.0) & (z_all <= 98.0)
    zp = z_all[m_post]
    p_ref = np.array(f2d["cases"]["ref_y1_nodisp"]["axial_profile_mpa"])[m_post]
    p_y2 = np.array(f2d["cases"]["routeA_y2_matched"]["axial_profile_mpa"])[m_post]
    p_f100 = np.array(f2d["cases"]["fit_ydes_1p00"]["axial_profile_mpa"])[m_post]
    p_f101 = np.array(f2d["cases"]["fit_ydes_1p01"]["axial_profile_mpa"])[m_post]

    ax_c.axvline(z_ref_foc, color=N["guide"], linestyle=":", linewidth=1.0, zorder=1)
    ax_c.plot(zp, p_ref, color=N["teal"], linewidth=2.2, label=r"Ref ($y=1$ CPU)")
    ax_c.plot(zp, p_y2, color=N["navy"], linestyle="--", linewidth=1.9, label=r"Route A ($y=2$)")
    ax_c.plot(zp, p_f100, color=N["amber"], linewidth=1.8, label=r"Fit $y_{\mathrm{des}}=1.00$")
    ax_c.plot(zp, p_f101, color=N["crimson"], linewidth=1.8, label=r"Fit $y_{\mathrm{des}}=1.01$")

    ax_c.annotate(
        "$+2.0\\,\\mathrm{mm}$\n($-30.4\\%$)",
        xy=(74.0, 0.70), xytext=(78.5, 1.01),
        fontsize=9.0, color=N["amber"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["amber"]),
    )
    ax_c.annotate(
        "$-53.3\\%$ peak\n($\\Delta z=-1.0\\,\\mathrm{mm}$)",
        xy=(70.6, 0.445), xytext=(56.5, 0.08),
        fontsize=8.9, color=N["crimson"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["crimson"]),
    )

    ax_c.set_xlim(33.0, 99.5)
    ax_c.set_ylim(0.03, 1.26)
    ax_c.set_xlabel(r"Axial depth $z$ ($\mathrm{mm}$)")
    ax_c.set_ylabel(r"On-axis $|p(0,z)|$ ($\mathrm{MPa}$)")
    ax_c.legend(loc="upper left", fontsize=8.8, handlelength=1.3, labelspacing=0.18)
    panel_tag(ax_c, "c", x=-0.22, y=1.05)

    # Panel d: 1-D Water-Skull-Water Slab Fabry-Perot Transmission |T(d)|
    ax_d = fig.add_subplot(gs[1, 1])
    slab = foc_data["slab_1d_sweep"]
    d_arr = np.array([float(r["thickness_mm"]) for r in slab])
    t_y2 = np.array([float(r["models"]["routeA_y2_matched"]["T_abs"]) for r in slab])
    t_f100 = np.array([float(r["models"]["fit_ydes_1p00"]["T_abs"]) for r in slab])
    t_f101 = np.array([float(r["models"]["fit_ydes_1p01"]["T_abs"]) for r in slab])

    d_dense = np.linspace(4.0, 10.0, 200)
    w = 2.0 * math.pi * 0.5e6
    kb = (w / C.c_bone) - 1j * (C.target_dB_cm_at_f0 * 100.0 / C.Np2dB)
    Zw = C.rho_water * C.c_water
    Zb = C.rho_bone * w / kb
    t_dense = np.abs(1.0 / (np.cos(kb * d_dense * 1e-3) + 0.5j * (Zb / Zw + Zw / Zb) * np.sin(kb * d_dense * 1e-3)))

    ax_d.plot(d_dense, t_dense, color=N["teal"], linewidth=2.0, label="Exact 3-layer slab")
    ax_d.scatter(d_arr, t_y2, s=34, marker="o", color=N["navy"], edgecolors="white", linewidths=0.7, zorder=5, label=r"Route A ($y=2$)")
    ax_d.plot(d_arr, t_f100, color=N["amber"], linestyle="--", linewidth=1.45)
    ax_d.scatter(d_arr, t_f100, s=34, marker="^", color=N["amber"], edgecolors="white", linewidths=0.65, zorder=4, label=r"Fit $y_{\mathrm{des}}=1.00$")
    ax_d.plot(d_arr, t_f101, color=N["crimson"], linestyle="-.", linewidth=1.45)
    ax_d.scatter(d_arr, t_f101, s=32, marker="s", color=N["crimson"], edgecolors="white", linewidths=0.65, zorder=4, label=r"Fit $y_{\mathrm{des}}=1.01$")

    ax_d.annotate(
        "$-60.2\\%$ at $6.5\\,\\mathrm{mm}$ (Fabry–Pérot shift)",
        xy=(6.5, 0.282), xytext=(4.05, 0.055),
        fontsize=8.8, color=N["crimson"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["crimson"]),
    )

    ax_d.set_xlim(3.8, 10.2)
    ax_d.set_ylim(0.01, 1.14)
    ax_d.set_xlabel(r"Skull thickness $d_{\mathrm{skull}}$ ($\mathrm{mm}$)")
    ax_d.set_ylabel(r"Slab transmission $|T|$")
    ax_d.legend(loc="upper right", ncol=2, fontsize=8.4, handlelength=1.15, columnspacing=0.7, labelspacing=0.20)
    panel_tag(ax_d, "d", x=-0.20, y=1.05)
    return fig


def make_fig12_broadband_causality(bb_data: dict) -> plt.Figure:
    fig = plt.figure(figsize=(7.6, 3.65))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.34)

    ax_a = fig.add_subplot(gs[0, 0])
    wf = bb_data["waveform_2cyc_60mm"]
    t_us = np.array(wf["t_us"])
    p_kk = np.array(wf["exact_kk_norm"])
    p_y2 = np.array(wf["routeA_y2_norm"])
    p_nd = np.array(wf["routeB_nodisp_norm"])
    t0 = float(wf["causal_arrival_t0_us"])

    ax_a.axvline(t0, color=N["guide"], linestyle=":", linewidth=1.0, zorder=1)
    ax_a.axhline(0.0, color=N["hairline"], linewidth=0.8, zorder=0)
    ax_a.plot(t_us, p_kk, color=N["teal"], linewidth=2.05, label=r"Exact causal KK ($y=1$)")
    ax_a.plot(t_us, p_y2, color=N["navy"], linewidth=1.75, label=r"Route A ($y=2$ matched)")
    ax_a.plot(t_us, p_nd, color=N["amber"], linestyle="--", linewidth=1.75, label=r"Route B ($y=1$, no_disp)")

    ax_a.annotate(
        "KK phase\nlag ($11.2\\%$)",
        xy=(21.75, 0.85), xytext=(23.3, 0.72),
        fontsize=9.0, color=N["amber"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["amber"]),
    )
    ax_a.annotate(
        "$\\omega^2$ roll-off\n($-9.1\\%$ pk)",
        xy=(20.96, -0.91), xytext=(22.5, -0.98),
        fontsize=9.0, color=N["navy"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["navy"]),
    )
    ax_a.text(16.25, -0.96, r"$t_0 = x/c_0$", fontsize=9.0, color=N["muted"])

    ax_a.set_xlim(16.0, 27.2)
    ax_a.set_ylim(-1.16, 1.56)
    ax_a.set_xlabel(r"Arrival time $t$ ($\mu\mathrm{s}$, $x=60\ \mathrm{mm}$)")
    ax_a.set_ylabel(r"Normalized pressure $p(t)/p_{\mathrm{KK,pk}}$")
    ax_a.legend(loc="upper left", fontsize=8.8, handlelength=1.3, labelspacing=0.18)
    panel_tag(ax_a, "a", x=-0.22, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    sw = bb_data["cycle_sweep"]
    ncyc = np.array([float(r["num_cycles"]) for r in sw])
    l2_8_y2 = np.array([float(r["skull_8mm"]["routeA_y2"]["waveform_l2_err_pct"]) for r in sw])
    l2_8_nd = np.array([float(r["skull_8mm"]["routeB_y1_nodisp"]["waveform_l2_err_pct"]) for r in sw])
    l2_60_y2 = np.array([float(r["waveguide_60mm"]["routeA_y2"]["waveform_l2_err_pct"]) for r in sw])
    l2_60_nd = np.array([float(r["waveguide_60mm"]["routeB_y1_nodisp"]["waveform_l2_err_pct"]) for r in sw])

    ax_b.axhspan(0.0, 3.0, color=N["teal_bg"], alpha=0.55, zorder=0)
    ax_b.plot(ncyc, l2_60_y2, color=N["crimson"], linestyle="--", linewidth=1.65, label=r"$y=2$ ($60\ \mathrm{mm}$ bone)")
    ax_b.scatter(ncyc, l2_60_y2, s=34, marker="s", color=N["crimson"], edgecolors="white", linewidths=0.65, zorder=4)

    ax_b.plot(ncyc, l2_60_nd, color=N["amber"], linestyle="--", linewidth=1.65, label=r"no_disp ($60\ \mathrm{mm}$ bone)")
    ax_b.scatter(ncyc, l2_60_nd, s=36, marker="D", color=N["amber"], edgecolors="white", linewidths=0.65, zorder=4)

    ax_b.plot(ncyc, l2_8_y2, color=N["navy"], linewidth=2.0, label=r"Route A: $y=2$ ($8\ \mathrm{mm}$ skull)")
    ax_b.scatter(ncyc, l2_8_y2, s=40, marker="o", color=N["navy"], edgecolors="white", linewidths=0.75, zorder=5)

    ax_b.plot(ncyc, l2_8_nd, color=N["teal"], linewidth=1.8, label=r"no_disp ($8\ \mathrm{mm}$ skull)")
    ax_b.scatter(ncyc, l2_8_nd, s=40, marker="^", color=N["teal"], edgecolors="white", linewidths=0.75, zorder=5)

    ax_b.annotate(
        "$<2.5\\%$ for $\\geq 3$ cyc\n($8\\,\\mathrm{mm}$ skull)",
        xy=(3.0, 2.55), xytext=(10.2, 8.6),
        fontsize=9.0, color=N["navy"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["navy"], connectionstyle="arc3,rad=-0.22"),
    )

    ax_b.set_xlim(0.8, 19.0)
    ax_b.set_ylim(0.0, 26.8)
    ax_b.set_xticks([1.5, 3, 5, 8, 12, 18])
    ax_b.set_xticklabels(["1.5", "3", "5", "8", "12", "18"])
    ax_b.set_xlabel(r"Toneburst length $N_{\mathrm{cycles}}$ ($0.5\ \mathrm{MHz}$)")
    ax_b.set_ylabel(r"Waveform $L_2$ error vs KK (%)")
    ax_b.legend(loc="upper right", fontsize=8.6, handlelength=1.25, labelspacing=0.20)
    panel_tag(ax_b, "b", x=-0.20, y=1.05)
    return fig


def make_fig13_multitissue_ct_stability(mt_data: dict) -> plt.Figure:
    fig = plt.figure(figsize=(7.6, 3.65))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.35)

    ax_a = fig.add_subplot(gs[0, 0])
    tm = mt_data["tissue_matrix"]
    yg = np.array([float(r["global_y"]) for r in tm])

    specs = [
        ("Brain", r"Brain ($0.58$)", N["teal"], "o"),
        ("Cortical", r"Cortical ($1.87$)", N["navy"], "s"),
        ("Diploe_5", r"Diploë ($5.0$)", N["amber"], "^"),
        ("Diploe_10", r"Porous diploë ($10.0$)", N["crimson"], "D"),
    ]
    ax_a.axhline(0.0, color=N["guide"], linewidth=0.9, zorder=1)
    ax_a.axvspan(1.94, 2.06, color=N["teal_bg"], alpha=0.6, zorder=0)

    for key, lbl, col, mk in specs:
        vals = np.array([float(r["tissues"][key]["att_err_pct"]) for r in tm])
        ax_a.plot(yg, vals, color=col, linewidth=1.8, label=lbl)
        ax_a.scatter(yg, vals, s=38, marker=mk, color=col, edgecolors="white", linewidths=0.75, zorder=4)

    ax_a.annotate(
        "All tissues $<0.5\\%$\nat global $y=2$",
        xy=(1.99, -1.0), xytext=(1.42, -26.0),
        fontsize=9.1, color=N["teal"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["teal"]),
    )

    ax_a.set_xlim(0.98, 2.08)
    ax_a.set_ylim(-82.0, 11.0)
    ax_a.set_xlabel(r"Global scalar $\mathrm{medium.alpha\_power}\ (y)$")
    ax_a.set_ylabel(r"Local attenuation error at $f_0$ (%)")
    ax_a.legend(loc="lower right", fontsize=8.6, handlelength=1.2, labelspacing=0.20, title=r"$\alpha_{\mathrm{lit}}$ ($\mathrm{dB/cm\cdot MHz}$)", title_fontsize=8.5)
    panel_tag(ax_a, "a", x=-0.22, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    sb = mt_data["stability_boundary_c2500"]
    yb = np.array(sb["y"])
    ac_kmin = np.array(sb["alpha_crit_kmin_db_cm_mhz"])
    ac_k0 = np.array(sb["alpha_crit_k0_db_cm_mhz"])

    ax_b.fill_between(yb, np.minimum(ac_kmin, 15.0), 15.0, color=N["rose_bg"], alpha=0.92, zorder=0)
    ax_b.plot(yb, ac_kmin, color=N["crimson"], linewidth=1.95, label=r"$M(k_{\min})=0$")
    ax_b.plot(yb, ac_k0, color=N["slate"], linestyle="--", linewidth=1.35, label=r"$M(k_0)=0$")

    ax_b.scatter([0.95], [1.867], s=55, marker="o", color=N["teal"], edgecolors="white", linewidths=0.9, zorder=5)
    ax_b.scatter([0.95], [6.00], s=58, marker="^", color=N["amber"], edgecolors="white", linewidths=0.9, zorder=5)
    ax_b.scatter([0.95], [9.50], s=72, marker="X", color=N["crimson"], edgecolors="white", linewidths=0.9, zorder=6)

    ax_b.annotate(
        "Cortical only\n(stable)",
        xy=(0.948, 1.87), xytext=(0.852, 1.25),
        fontsize=8.9, color=N["teal"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["teal"]),
    )
    ax_b.annotate(
        "Diploë $9.5$\nblows up\n($10^{61}\\,\\mathrm{Pa}$)",
        xy=(0.946, 9.50), xytext=(0.850, 8.2),
        fontsize=8.8, color=N["crimson"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.85, color=N["crimson"]),
    )
    ax_b.text(0.852, 4.4, "Stable zone\n($M > 0$)", fontsize=9.0, color=N["slate"], fontweight="medium")

    ax_b.set_xlim(0.845, 0.998)
    ax_b.set_ylim(0.0, 14.4)
    ax_b.set_xlabel(r"Exponent $y < 1$ (diploë $c_0=2500\ \mathrm{m/s}$)")
    ax_b.set_ylabel(r"Voxel $\alpha_{\mathrm{lit}}(\mathbf{r})$ ($\mathrm{dB/cm\cdot MHz}$)")
    ax_b.legend(loc="upper right", fontsize=8.6, handlelength=1.2, labelspacing=0.18)
    panel_tag(ax_b, "b", x=-0.20, y=1.05)
    return fig


def regenerate_v12_figures(results_dir: str, figures_dir: str) -> list[str]:
    apply_nature_style()
    foc_data = _load(results_dir, "transcranial_focusing_2d.json")
    bb_data = _load(results_dir, "broadband_pulse_causality.json")
    mt_data = _load(results_dir, "multitissue_ct_stability.json")

    specs = [
        ("fig0_graphical_abstract.png", make_fig0_graphical_abstract()),
        ("fig11_transcranial_focusing_aberration.png", make_fig11_transcranial_focusing(foc_data)),
        ("fig12_broadband_pulse_and_causality.png", make_fig12_broadband_causality(bb_data)),
        ("fig13_multitissue_ct_voxel_stability.png", make_fig13_multitissue_ct_stability(mt_data)),
    ]
    return [save_nature_fig(fig, os.path.join(figures_dir, name)) for name, fig in specs]


def main() -> None:
    results_dir = os.path.join(REPO_ROOT, "results")
    figures_dir = os.path.join(REPO_ROOT, "figures")
    for p in regenerate_v12_figures(results_dir, figures_dir):
        print("Wrote", p)


if __name__ == "__main__":
    main()
