"""Regenerate primary and v1.1.0 diagnostic figures (fig1 through fig10) in Nature style from results/*.json."""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(THIS_DIR)
if THIS_DIR not in sys.path:
    sys.path.insert(0, THIS_DIR)

import constants as C
from plot_style import NATURE as N, apply_nature_style, panel_tag, resolve_vertical_positions, save_nature_fig


def _load(results_dir: str, name: str):
    with open(os.path.join(results_dir, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def _make_tone_burst(fs: float, f0: float, num_cycles: int) -> np.ndarray:
    dt = 1.0 / fs
    t = np.arange(0.0, num_cycles / f0 + 0.5 * dt, dt)
    half = (len(t) - 1) / 2.0
    sigma = half / 3.0 if half > 0 else 1.0
    window = np.exp(-0.5 * (((np.arange(len(t)) - half) / sigma) ** 2))
    return window * np.sin(2.0 * np.pi * f0 * t)


def _simulate_1d_trace(f_MHz: float, coeff: float, y: float, mode: str = "default",
                       Nx: int = 512, dx: float = 0.5e-3, c0: float = 3100.0, rho0: float = 2200.0,
                       t_end: float = 95e-6, cfl: float = 0.25, sensor_offset_grid: int = 172):
    dt = cfl * dx / c0
    Nt = int(np.floor(t_end / dt)) + 1
    k_vec = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    k_abs = np.abs(k_vec)
    kappa = np.sinc((c0 * k_abs * dt / 2.0) / np.pi)
    ddx_k_pos = 1j * k_vec * np.exp(1j * k_vec * dx / 2.0) * kappa
    ddx_k_neg = 1j * k_vec * np.exp(-1j * k_vec * dx / 2.0) * kappa

    no_disp = (abs(y - 1.0) < 1e-12 or mode == "no_dispersion")
    a0 = C.db2neper(coeff, y)
    absorb_tau = -2.0 * a0 * (c0 ** (y - 1.0))
    absorb_eta = 0.0 if no_disp else 2.0 * a0 * (c0 ** y) * math.tan(math.pi * y / 2.0)

    nabla1 = np.zeros_like(k_abs)
    nabla2 = np.zeros_like(k_abs)
    nz = k_abs > 0
    nabla1[nz] = k_abs[nz] ** (y - 2.0)
    nabla2[nz] = k_abs[nz] ** (y - 1.0)

    pml_size = 20
    pml_alpha = 2.0
    pml_x = np.zeros(Nx)
    pml_x_sgx = np.zeros(Nx)
    idx_l = np.arange(1, pml_size + 1)
    pml_x[:pml_size] = pml_alpha * (c0 / dx) * (((pml_size - idx_l + 1) / pml_size) ** 4)
    pml_x[-pml_size:] = pml_alpha * (c0 / dx) * ((idx_l / pml_size) ** 4)
    pml_x_sgx[:pml_size] = np.maximum(pml_alpha * (c0 / dx) * (((pml_size - (idx_l + 0.5) + 1) / pml_size) ** 4), 0.0)
    pml_x_sgx[-pml_size:] = np.maximum(pml_alpha * (c0 / dx) * (((idx_l - 0.5) / pml_size) ** 4), 0.0)
    e_pml_rho = np.exp(-pml_x * dt / 2.0)
    e_pml_u = np.exp(-pml_x_sgx * dt / 2.0)

    source_idx = 34
    sensor_idx = source_idx + sensor_offset_grid
    tb = _make_tone_burst(1.0 / dt, f_MHz * 1e6, 18)
    src_scale = 2.0 * dt / (c0 * dx)

    ux = np.zeros(Nx)
    rhox = np.zeros(Nx)
    p = np.zeros(Nx)
    trace = np.zeros(Nt)

    for n in range(Nt):
        dpdx = np.fft.ifft(ddx_k_pos * np.fft.fft(p)).real
        ux = e_pml_u * (e_pml_u * ux - (dt / rho0) * dpdx)
        duxdx = np.fft.ifft(ddx_k_neg * np.fft.fft(ux)).real
        rhox = e_pml_rho * (e_pml_rho * rhox - dt * rho0 * duxdx)
        if n < len(tb):
            rhox[source_idx] += (src_scale / c0) * tb[n]
        visc = np.fft.ifft(nabla1 * np.fft.fft(rho0 * duxdx)).real
        disp = np.fft.ifft(nabla2 * np.fft.fft(rhox)).real
        p = (c0 ** 2) * (rhox + absorb_tau * visc - absorb_eta * disp)
        trace[n] = p[sensor_idx]

    return np.arange(Nt) * dt * 1e6, trace


def make_fig1(res_y2: dict, n_sweep: list) -> plt.Figure:
    """Figure 1: Reference-frequency calibration comparison + Beer-Lambert spatial decay (1x2 Nature pair)."""
    by_y = {round(float(item["n"]), 3): item for item in n_sweep if "frequency_sweep" in item}
    fig = plt.figure(figsize=(7.6, 3.5))
    gs = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.0, 1.05], wspace=0.44)

    ax_a = fig.add_subplot(gs[0, 0])
    cal_u = res_y2["calibration"]["uncorrected"]
    cal_c = res_y2["calibration"]["corrected"]
    targ = float(cal_c["target_dB_cm"])

    rows = [
        ("Uncorr. $y=2$", float(cal_u["attenuation_dB_cm"]), float(cal_u["relative_error_percent"]), N["crimson"]),
        ("Raw $y=1.05$", float(by_y[1.05]["calibration"]["corrected"]["attenuation_dB_cm"]), float(by_y[1.05]["calibration"]["corrected"]["relative_error_percent"]), N["amber"]),
        ("Cal. $y=2$", float(cal_c["attenuation_dB_cm"]), float(cal_c["relative_error_percent"]), N["navy"]),
        ("Exact $y=1$", float(by_y[1.0]["calibration"]["corrected"]["attenuation_dB_cm"]), float(by_y[1.0]["calibration"]["corrected"]["relative_error_percent"]), N["teal"]),
    ]
    ax_a.plot([targ, targ], [-0.45, 3.45], color=N["teal"], linestyle="--", linewidth=1.4, zorder=1)
    ax_a.text(targ - 0.02, 3.60, rf"Target ${targ:.3f}$", fontsize=10.2, color=N["teal"], ha="right", va="bottom", fontweight="semibold")

    for idx, (_, val, err, col) in enumerate(rows):
        ax_a.plot([0.0, val], [idx, idx], color=col, linewidth=2.6, alpha=0.88, zorder=2)
        ax_a.scatter([val], [idx], s=76, color=col, edgecolors="white", linewidths=1.0, zorder=4)
        ax_a.text(0.03, idx + 0.22, f"{val:.3f} ({err:+.1f}%)", fontsize=10.0, color=col, fontweight="semibold", ha="left", va="bottom")

    ax_a.set_yticks(np.arange(len(rows)))
    ax_a.set_yticklabels([r[0] for r in rows], fontsize=10.4)
    ax_a.set_xlim(0.0, 1.12)
    ax_a.set_ylim(-0.45, 4.25)
    ax_a.set_xlabel(r"Attenuation at $0.5\ \mathrm{MHz}$ ($\mathrm{dB/cm}$)")
    panel_tag(ax_a, "a", x=-0.38, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    x_mm = np.array(cal_c["distances_m"]) * 1e3
    x_line = np.linspace(22.0, 130.0, 100)

    def loss_db(rec):
        lnp = np.array(rec["ln_p_max"], dtype=float)
        return (lnp - lnp[0]) * C.Np2dB

    ax_b.plot(x_line, -targ * (x_line - 26.0) / 10.0, color=N["teal"], linestyle="--", linewidth=1.8, zorder=2, label="Target")
    for rec, col, mk, lbl in [
        (cal_u, N["crimson"], "^", "Uncorr. $y=2$ ($-50.2\\%$)"),
        (cal_c, N["navy"], "o", "Cal. $y=2$ ($-1.1\\%$)"),
    ]:
        pts = loss_db(rec)
        slope_mm = float(rec["attenuation_dB_cm"]) / 10.0
        ax_b.plot(x_line, -slope_mm * (x_line - 26.0), color=col, linewidth=1.7, zorder=3)
        ax_b.scatter(x_mm, pts, s=42, marker=mk, color=col, edgecolors="white", linewidths=0.85, zorder=4, label=lbl)

    ax_b.legend(loc="lower left", fontsize=9.4, handlelength=1.2, labelspacing=0.22)
    ax_b.set_xlim(21, 132)
    ax_b.set_ylim(-11.2, 0.8)
    ax_b.set_xlabel(r"Sensor distance $x$ ($\mathrm{mm}$)")
    ax_b.set_ylabel(r"Decay $20\log_{10}|p/p_1|$ ($\mathrm{dB}$)")
    panel_tag(ax_b, "b", x=-0.25, y=1.05)
    return fig


def make_fig2(res_y2: dict) -> plt.Figure:
    """Figure 2: Standalone broadband quadratic vs linear frequency sweep (0.2-1.0 MHz)."""
    fig, ax_b = plt.subplots(figsize=(5.0, 3.6))
    sweep = res_y2["frequency_sweep"]
    fs = np.array([float(r["frequency_MHz"]) for r in sweep])
    meas = np.array([float(r["attenuation_dB_cm"]) for r in sweep])
    f_dense = np.linspace(0.18, 1.03, 220)
    t_dense = C.alpha_lit_dB_cm_MHz * f_dense
    c_dense = C.alpha_coeff_corrected * (f_dense ** 2)
    u_dense = C.alpha_coeff_uncorrected * (f_dense ** 2)

    m_lo = f_dense <= 0.5
    m_hi = f_dense >= 0.5
    ax_b.fill_between(f_dense[m_lo], c_dense[m_lo], t_dense[m_lo], color="#DBEAFE", alpha=0.55, zorder=0)
    ax_b.fill_between(f_dense[m_hi], t_dense[m_hi], c_dense[m_hi], color="#FEF3C7", alpha=0.65, zorder=0)

    ax_b.plot(f_dense, u_dense, linestyle=":", linewidth=1.6, color=N["slate"], label=r"Uncorr. $y=2$ ($\alpha_{\mathrm{lit}} f^2$)")
    ax_b.plot(f_dense, t_dense, linestyle="--", linewidth=1.8, color=N["teal"], label=r"Linear target ($\alpha_{\mathrm{lit}} f$)")
    ax_b.plot(fs, meas, color=N["navy"], linewidth=2.0, zorder=4, label=r"$f_0$-matched $y=2$")
    ax_b.scatter(fs, meas, s=48, color=N["navy"], edgecolors="white", linewidths=0.9, zorder=5)

    ax_b.annotate(
        "Matched at $f_0$\n($-1.14\\%$)",
        xy=(0.50, meas[3]), xytext=(0.21, 1.55),
        fontsize=10.0, color=N["navy"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.95, color=N["navy"], connectionstyle="arc3,rad=0.14"),
    )
    ax_b.annotate(
        "$+95.5\\%$ at $2 f_0$",
        xy=(1.00, meas[-1] + 0.06), xytext=(1.00, 4.05),
        ha="right", va="bottom",
        fontsize=10.2, color=N["crimson"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.95, color=N["crimson"]),
    )
    ax_b.set_xlim(0.18, 1.04)
    ax_b.set_ylim(0, 4.65)
    ax_b.set_xlabel(r"Frequency $f$ ($\mathrm{MHz}$)")
    ax_b.set_ylabel(r"Attenuation $\alpha(f)$ ($\mathrm{dB/cm}$)")
    ax_b.legend(loc="upper left", fontsize=9.6, handlelength=1.3, labelspacing=0.22)
    return fig


def make_fig3(n_sweep: list) -> plt.Figure:
    """Figure 3: 1x2 side-by-side (a) Well-behaved exponents vs (b) Near-y=1 dispersion shift."""
    by_y = {round(float(item["n"]), 3): item for item in n_sweep if "frequency_sweep" in item}
    fig = plt.figure(figsize=(7.8, 3.6))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.42)
    ideal_f = np.linspace(0.20, 1.00, 160)

    ax_c = fig.add_subplot(gs[0, 0])
    well_specs = [
        (2.5, N["violet"], "s"),
        (2.1, N["cobalt"], "^"),
        (2.0, N["navy"], "o"),
        (1.5, N["teal"], "D"),
        (0.5, N["amber"], "v"),
    ]
    end_c = []
    for yv, col, mk in well_specs:
        item = by_y[round(yv, 3)]
        f_arr = np.array([float(r["frequency_MHz"]) for r in item["frequency_sweep"]])
        e_arr = np.array([float(r["relative_error_percent"]) for r in item["frequency_sweep"]])
        ideal = 100.0 * ((ideal_f / 0.5) ** (yv - 1.0) - 1.0)
        ax_c.plot(ideal_f, ideal, linestyle="--", linewidth=1.2, color=col, alpha=0.55)
        ax_c.plot(f_arr, e_arr, color=col, linewidth=1.8)
        ax_c.scatter(f_arr, e_arr, s=38, marker=mk, color=col, edgecolors="white", linewidths=0.8, zorder=4)
        end_c.append(float(e_arr[-1]))

    ax_c.plot([0.18, 1.00], [0.0, 0.0], color=N["guide"], linewidth=0.85, zorder=1)
    ax_c.plot([0.5, 0.5], [-95, 95], color=N["guide"], linewidth=0.85, linestyle=":", zorder=1)
    adj_c = resolve_vertical_positions(end_c, min_gap=39.0)
    for (yv, col, _), _, py in zip(well_specs, end_c, adj_c):
        ax_c.text(1.03, py, f"${yv:.1f}$", fontsize=10.0, color=col, fontweight="semibold", va="center", ha="left")

    ax_c.plot([], [], color=N["ink"], linewidth=1.8, label="k-Wave")
    ax_c.plot([], [], color=N["ink"], linewidth=1.25, linestyle="--", label="Ideal")
    ax_c.legend(loc="upper left", fontsize=9.6, handlelength=1.3)
    ax_c.set_xlim(0.18, 1.22)
    ax_c.set_ylim(-95, 215)
    ax_c.set_xlabel(r"Frequency $f$ ($\mathrm{MHz}$)")
    ax_c.set_ylabel(r"Relative error (%)")
    panel_tag(ax_c, "a", x=-0.25, y=1.05)

    ax_d = fig.add_subplot(gs[0, 1])
    near_specs = [
        (0.9, N["crimson"], "o", "$0.90$"),
        (1.0, N["teal"], "s", "$1.00$"),
        (1.1, N["amber"], "^", "$1.10$"),
        (1.05, N["navy"], "D", "$1.05$"),
    ]
    end_d = []
    for yv, col, mk, _ in near_specs:
        item = by_y[round(yv, 3)]
        f_arr = np.array([float(r["frequency_MHz"]) for r in item["frequency_sweep"]])
        e_arr = np.array([float(r["relative_error_percent"]) for r in item["frequency_sweep"]])
        if abs(yv - 1.0) > 1e-6:
            ideal = 100.0 * ((ideal_f / 0.5) ** (yv - 1.0) - 1.0)
            ax_d.plot(ideal_f, ideal, linestyle="--", linewidth=1.2, color=col, alpha=0.50)
        ax_d.plot(f_arr, e_arr, color=col, linewidth=1.85)
        ax_d.scatter(f_arr, e_arr, s=40, marker=mk, color=col, edgecolors="white", linewidths=0.8, zorder=4)
        end_d.append(float(e_arr[-1]))

    ax_d.plot([0.18, 1.00], [0.0, 0.0], color=N["guide"], linewidth=0.85, zorder=1)
    ax_d.axvline(0.5, color=N["guide"], linewidth=0.85, linestyle=":", zorder=1)
    ax_d.annotate("", xy=(0.5, -22.44), xytext=(0.5, 0.0), arrowprops=dict(arrowstyle="<->", color=N["navy"], lw=1.2))
    ax_d.text(0.53, -18.8, "$-22.4\\%$", fontsize=10.0, color=N["navy"], fontweight="semibold")
    ax_d.annotate("", xy=(0.5, 13.11), xytext=(0.5, 0.0), arrowprops=dict(arrowstyle="<->", color=N["crimson"], lw=1.2))
    ax_d.text(0.53, 16.5, "$+13.1\\%$", fontsize=10.0, color=N["crimson"], fontweight="semibold")

    adj_d = resolve_vertical_positions(end_d, min_gap=10.2)
    for (_, col, _, lbl), _, py in zip(near_specs, end_d, adj_d):
        ax_d.text(1.03, py, lbl, fontsize=10.0, color=col, fontweight="semibold", va="center", ha="left")

    ax_d.set_xlim(0.18, 1.22)
    ax_d.set_ylim(-29, 29)
    ax_d.set_xlabel(r"Frequency $f$ ($\mathrm{MHz}$)")
    ax_d.set_ylabel(r"Relative error (%)")
    panel_tag(ax_d, "b", x=-0.22, y=1.05)
    return fig


def make_fig4(n_sweep: list) -> plt.Figure:
    """Figure 4: Standalone 1.0 MHz exponent summary & near-y=1 dispersion dip."""
    fig, ax_a = plt.subplots(figsize=(5.0, 3.6))
    valid = [item for item in n_sweep if "frequency_sweep" in item]
    ys_all = np.array([float(item["n"]) for item in valid])
    err_1mhz = np.array([
        float([r for r in item["frequency_sweep"] if abs(float(r["frequency_MHz"]) - 1.0) < 1e-6][0]["relative_error_percent"])
        for item in valid
    ])

    y_dense = np.linspace(0.45, 2.55, 240)
    ideal_1mhz = 100.0 * ((2.0 ** (y_dense - 1.0)) - 1.0)

    ax_a.axvspan(0.86, 1.16, color=N["rose_bg"], alpha=0.65, zorder=0)
    ax_a.axhline(0.0, color=N["guide"], linewidth=0.85, zorder=1)
    ax_a.plot(y_dense, ideal_1mhz, color=N["slate"], linestyle="--", linewidth=1.7, label=r"Ideal ratio $2^{y-1}-1$")

    m_sens = (ys_all >= 0.88) & (ys_all <= 1.15) & (np.abs(ys_all - 1.0) > 1e-6)
    m_nodisp = np.abs(ys_all - 1.0) < 1e-6
    m_use = ~(m_sens | m_nodisp)

    ax_a.scatter(ys_all[m_use], err_1mhz[m_use], s=48, color=N["navy"], edgecolors="white", linewidths=0.85, zorder=4, label="Usable dispersive")
    ax_a.scatter(ys_all[m_sens], err_1mhz[m_sens], s=52, marker="D", color=N["crimson"], edgecolors="white", linewidths=0.85, zorder=5, label="Near-$y=1$ dispersive")
    ax_a.scatter(ys_all[m_nodisp], err_1mhz[m_nodisp], s=110, marker="*", color=N["teal"], zorder=6, label="$y=1.0$ (no_disp)")

    idx_105 = int(np.argmin(np.abs(ys_all - 1.05)))
    ax_a.annotate(
        "Dispersion dip\n($y=1.05$: $-21.2\\%$)",
        xy=(1.05, err_1mhz[idx_105]), xytext=(1.35, -38.0),
        fontsize=9.8, color=N["crimson"], fontweight="semibold",
        arrowprops=dict(arrowstyle="->", lw=0.9, color=N["crimson"]),
    )

    ax_a.set_xlim(0.42, 2.60)
    ax_a.set_ylim(-48, 208)
    ax_a.set_xlabel(r"Power-law exponent $y$")
    ax_a.set_ylabel(r"Error at $1.0\ \mathrm{MHz}$ (%)")
    ax_a.legend(loc="upper left", fontsize=9.2, handlelength=1.2, labelspacing=0.20)
    return fig


def make_fig5(sing_scan: list) -> plt.Figure:
    """Figure 5: Coupled 1x2 (a) Attenuation pole + (b) Companion phase-speed pole across y in [0.75, 1.35]."""
    fig = plt.figure(figsize=(7.8, 3.6))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.44)

    y_L = np.linspace(0.75, 0.9855, 280)
    y_R = np.linspace(1.004, 1.35, 280)

    def eval_branch(arr):
        e_sc, e_k0, c_sc = [], [], []
        for yv in arr:
            cf = C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, float(yv), 0.5)
            asc, csc = C.treeby_self_consistent_dispersion(0.5, cf, float(yv), 3100.0)
            ak0 = C.treeby_actual_attenuation_db_cm(0.5, cf, float(yv), 3100.0)
            e_sc.append(100.0 * (asc - C.target_dB_cm_at_f0) / C.target_dB_cm_at_f0 if math.isfinite(asc) else np.nan)
            e_k0.append(100.0 * (ak0 - C.target_dB_cm_at_f0) / C.target_dB_cm_at_f0 if math.isfinite(ak0) else np.nan)
            c_sc.append(csc if math.isfinite(csc) else np.nan)
        return np.array(e_sc), np.array(e_k0), np.array(c_sc)

    esc_L, ek0_L, csc_L = eval_branch(y_L)
    esc_R, ek0_R, csc_R = eval_branch(y_R)

    hi = [r for r in sing_scan if r["field_status"] == "stable" and (r.get("fit_R2") or 0) >= 0.99]
    df = [r for r in sing_scan if r["field_status"] == "stable" and (r.get("fit_R2") or 0) < 0.99]
    yh = [float(r["y"]) for r in hi]
    eh = [float(r["relative_error_percent"]) for r in hi]
    ch = [float(r["measured_phase_speed_m_s"]) for r in hi]

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    for axx in (ax_a, ax_b):
        axx.axvspan(0.9866, 1.000, color=N["rose_bg"], alpha=0.92, zorder=0)
        axx.axvline(1.000, color=N["crimson"], linewidth=0.9, linestyle="--", alpha=0.8)

    ax_a.axhline(0.0, color=N["guide"], linewidth=0.8, zorder=1)
    ax_a.plot(y_L, ek0_L, color=N["muted"], linestyle="--", linewidth=1.25, label=r"$k_0$ PDE")
    ax_a.plot(y_R, ek0_R, color=N["muted"], linestyle="--", linewidth=1.25)
    ax_a.plot(y_L, esc_L, color=N["navy"], linewidth=1.9, label="Exact PDE")
    ax_a.plot(y_R, esc_R, color=N["navy"], linewidth=1.9)
    ax_a.scatter(yh, eh, s=36, color=N["crimson"], edgecolors="white", linewidths=0.8, zorder=5, label="k-Wave")
    if df:
        ax_a.scatter([float(df[0]["y"])], [float(df[0]["relative_error_percent"])], s=44, facecolors="white", edgecolors=N["slate"], linewidths=1.3, zorder=6)

    ax_a.annotate("$+190.5\\%$", xy=(0.98, 190.45), xytext=(0.755, 162.0), fontsize=10.0, color=N["navy"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="-", lw=0.85, color=N["navy"]))
    ax_a.annotate("$-57.4\\%$", xy=(1.01, -57.37), xytext=(1.10, -78.0), fontsize=10.0, color=N["crimson"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="-", lw=0.85, color=N["crimson"]))
    ax_a.set_xlim(0.74, 1.36)
    ax_a.set_ylim(-98, 240)
    ax_a.set_xlabel(r"Exponent $y$")
    ax_a.set_ylabel(r"Attenuation error (%)")
    ax_a.legend(loc="upper right", fontsize=9.4, handlelength=1.2, labelspacing=0.20)
    panel_tag(ax_a, "a", x=-0.25, y=1.05)

    ax_b.axhline(3100.0, color=N["teal"], linestyle=":", linewidth=1.1, zorder=1)
    ax_b.plot(y_L, csc_L, color=N["navy"], linewidth=1.9)
    ax_b.plot(y_R, csc_R, color=N["navy"], linewidth=1.9)
    ax_b.scatter(yh, ch, s=36, color=N["crimson"], edgecolors="white", linewidths=0.8, zorder=5)
    ax_b.annotate("$4798\\ \\mathrm{m/s}$\n($+54.8\\%$)", xy=(1.01, 4797.9), xytext=(1.075, 4350.0), fontsize=9.8, color=N["crimson"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="-", lw=0.85, color=N["crimson"]))
    ax_b.annotate("$1819\\ \\mathrm{m/s}$", xy=(0.98, 1818.7), xytext=(0.755, 1650.0), fontsize=9.8, color=N["navy"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="-", lw=0.85, color=N["navy"]))
    ax_b.text(0.755, 3420, r"$c_0 = 3100$", fontsize=9.6, color=N["teal"], ha="left", fontweight="semibold")
    ax_b.set_xlim(0.74, 1.36)
    ax_b.set_ylim(1380, 5400)
    ax_b.set_xlabel(r"Exponent $y$")
    ax_b.set_ylabel(r"Phase speed $c_p$ ($\mathrm{m/s}$)")
    panel_tag(ax_b, "b", x=-0.25, y=1.05)
    return fig


def make_fig6(res_y1: dict, res_y11: dict) -> plt.Figure:
    """Figure 6: 1x2 no_dispersion broadband comparison (a) Attenuation + (b) Relative error."""
    fig = plt.figure(figsize=(7.6, 3.5))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.42)

    s10 = res_y1["frequency_sweep"]
    s11 = res_y11["frequency_sweep"]
    f10 = np.array([float(r["frequency_MHz"]) for r in s10])
    a10 = np.array([float(r["attenuation_dB_cm"]) for r in s10])
    e10 = np.array([float(r["relative_error_percent"]) for r in s10])
    t10 = np.array([float(r["target_dB_cm"]) for r in s10])
    f11 = np.array([float(r["frequency_MHz"]) for r in s11])
    a11 = np.array([float(r["attenuation_dB_cm"]) for r in s11])
    e11 = np.array([float(r["relative_error_percent"]) for r in s11])

    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.plot(f10, t10, color=N["slate"], linestyle="--", linewidth=1.7, label="Target")
    ax_a.plot(f10, a10, color=N["teal"], linewidth=2.0, label="$y=1.0$ (no_disp)")
    ax_a.scatter(f10, a10, s=42, color=N["teal"], edgecolors="white", linewidths=0.85, zorder=4)
    ax_a.plot(f11, a11, color=N["amber"], linewidth=1.9, label="$y=1.1$ (no_disp)")
    ax_a.scatter(f11, a11, s=42, marker="^", color=N["amber"], edgecolors="white", linewidths=0.85, zorder=4)
    ax_a.set_xlim(0.18, 1.03)
    ax_a.set_ylim(0.25, 2.12)
    ax_a.set_xlabel(r"Frequency $f$ ($\mathrm{MHz}$)")
    ax_a.set_ylabel(r"Attenuation $\alpha(f)$ ($\mathrm{dB/cm}$)")
    ax_a.legend(loc="upper left", fontsize=9.4, handlelength=1.2, labelspacing=0.20)
    panel_tag(ax_a, "a", x=-0.24, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axhspan(-2.0, 2.0, color=N["teal_bg"], alpha=0.55, zorder=0)
    ax_b.axhline(0.0, color=N["guide"], linewidth=0.85)
    ax_b.axvline(0.5, color=N["guide"], linestyle=":", linewidth=0.85)
    ax_b.plot(f10, e10, color=N["teal"], linewidth=2.0)
    ax_b.scatter(f10, e10, s=42, color=N["teal"], edgecolors="white", linewidths=0.85, zorder=4)
    ax_b.plot(f11, e11, color=N["amber"], linewidth=1.9)
    ax_b.scatter(f11, e11, s=42, marker="^", color=N["amber"], edgecolors="white", linewidths=0.85, zorder=4)
    ax_b.text(0.55, -4.5, r"$-0.16\%$ to $-1.59\%$", fontsize=9.8, color=N["teal"], fontweight="semibold")
    ax_b.text(0.55, 5.5, r"$-8.9\%$ to $+5.4\%$", fontsize=9.8, color=N["amber"], fontweight="semibold")
    ax_b.set_xlim(0.18, 1.03)
    ax_b.set_ylim(-10.8, 8.8)
    ax_b.set_xlabel(r"Frequency $f$ ($\mathrm{MHz}$)")
    ax_b.set_ylabel(r"Relative error (%)")
    panel_tag(ax_b, "b", x=-0.24, y=1.05)
    return fig


def make_fig7_wavepacket_and_phase(sing_scan: list) -> plt.Figure:
    """Figure 7 (NEW): 1x2 (a) 18-cycle ultrasound wavepacket arrival advance + (b) 2-D dispersion phase diagram."""
    t_ref, p_y1_nodisp = _simulate_1d_trace(0.5, C.alpha_lit_dB_cm_MHz, 1.0, mode="no_dispersion")
    _, p_y2_cal = _simulate_1d_trace(0.5, C.alpha_coeff_corrected, 2.0, mode="default")
    _, p_y101_raw = _simulate_1d_trace(0.5, C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, 1.01, 0.5), 1.01, mode="default")
    _, p_y101_fit = _simulate_1d_trace(0.5, 4.4853, 1.0237, mode="default")

    norm_s = np.max(np.abs(p_y1_nodisp))
    p_y1_nodisp /= norm_s
    p_y2_cal /= norm_s
    p_y101_raw /= norm_s
    p_y101_fit /= norm_s

    fig = plt.figure(figsize=(7.8, 3.6))
    gs = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.05, 1.0], wspace=0.44)

    ax_a = fig.add_subplot(gs[0, 0])
    amp_scale = 0.36
    traces_a = [
        (6.30, p_y1_nodisp, N["teal"], "Exact $y=1$"),
        (4.20, p_y2_cal, N["navy"], "Cal. $y=2$"),
        (2.10, p_y101_fit, N["amber"], "Fitted $1.01$"),
        (0.00, p_y101_raw, N["crimson"], "Raw $1.01$"),
    ]
    t_nom = 18.0 + 86.0 / 3.100
    t_fast = 18.0 + 86.0 / 4.798

    ax_a.fill_betweenx([-0.90, 7.20], t_fast, t_nom, color=N["rose_bg"], alpha=0.45, zorder=0)
    ax_a.plot([t_nom, t_nom], [-0.90, 7.20], color=N["teal"], linestyle=":", linewidth=1.1, alpha=0.85, zorder=1)
    ax_a.plot([t_fast, t_fast], [-0.90, 7.20], color=N["crimson"], linestyle=":", linewidth=1.1, alpha=0.85, zorder=1)

    for y_off, sig, col, _ in traces_a:
        ax_a.plot([13.0, 78.5], [y_off, y_off], color=N["hairline"], linewidth=0.75, zorder=1)
        ax_a.plot(t_ref, y_off + amp_scale * sig, color=col, linewidth=1.35, zorder=3)

    ax_a.annotate("", xy=(t_fast, 7.15), xytext=(t_nom, 7.15), arrowprops=dict(arrowstyle="<->", color=N["crimson"], lw=1.1, shrinkA=0, shrinkB=0))
    ax_a.text(0.5 * (t_fast + t_nom), 7.45, r"$\Delta t = -9.8\ \mu\mathrm{s}$", fontsize=10.4, color=N["crimson"], ha="center", va="bottom", fontweight="semibold")
    ax_a.text(77.8, 2.10 + 0.25, "Early", fontsize=9.9, color=N["amber"], ha="right", va="bottom", style="italic")
    ax_a.text(77.8, 0.00 + 0.25, "+69%", fontsize=9.9, color=N["crimson"], ha="right", va="bottom", fontweight="semibold")

    ax_a.set_xlim(13.0, 79.0)
    ax_a.set_ylim(-0.95, 8.75)
    ax_a.set_yticks([t[0] for t in traces_a])
    ax_a.set_yticklabels([t[3] for t in traces_a], fontsize=10.2)
    ax_a.set_xlabel(r"Time $t$ ($\mu\mathrm{s}$) at $86\ \mathrm{mm}$")
    panel_tag(ax_a, "a", x=-0.38, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    for sp in ("top", "right"):
        ax_b.spines[sp].set_visible(True)
        ax_b.spines[sp].set_linewidth(0.95)
        ax_b.spines[sp].set_color(N["axis"])

    y_grid = np.linspace(0.88, 1.15, 220)
    a_np_grid = np.linspace(4.0, 42.0, 180)
    CP_SHIFT = np.full((len(a_np_grid), len(y_grid)), np.nan)
    BLOWUP = np.zeros((len(a_np_grid), len(y_grid)), dtype=bool)

    for i, a_np in enumerate(a_np_grid):
        a_lit_db = a_np * C.Np2dB / 100.0
        for j, yv in enumerate(y_grid):
            if abs(yv - 1.0) < 1e-4:
                BLOWUP[i, j] = True
                continue
            coeff = C.matched_alpha_coeff(a_lit_db, float(yv), 0.5)
            mk0 = C.treeby_stiffness_multiplier(0.5, coeff, float(yv), 3100.0)
            if not math.isfinite(mk0) or mk0 <= 0.0:
                BLOWUP[i, j] = True
            else:
                _, cp_sc = C.treeby_self_consistent_dispersion(0.5, coeff, float(yv), 3100.0)
                if math.isfinite(cp_sc):
                    CP_SHIFT[i, j] = np.clip(100.0 * (cp_sc - 3100.0) / 3100.0, -55.0, 85.0)

    norm = TwoSlopeNorm(vmin=-50.0, vcenter=0.0, vmax=80.0)
    Yg, Ag = np.meshgrid(y_grid, a_np_grid)
    pcm = ax_b.pcolormesh(Yg, Ag, CP_SHIFT, cmap="RdBu_r", norm=norm, shading="auto", rasterized=True)
    ax_b.contourf(Yg, Ag, BLOWUP.astype(float), levels=[0.5, 1.5], colors=["#1E293B"], alpha=0.92)
    ax_b.contour(Yg, Ag, BLOWUP.astype(float), levels=[0.5], colors=["#0F172A"], linewidths=1.0)

    cs = ax_b.contour(Yg, Ag, CP_SHIFT, levels=[-15, 10, 25], colors="#0F172A", linewidths=0.8, linestyles=["--", "-", "-"], alpha=0.68)
    ax_b.clabel(cs, fmt="%+d%%", fontsize=9.4, inline=True, manual=[(0.932, 32.0), (1.068, 13.5), (1.033, 32.5)])

    ax_b.axhline(21.5, color="#334155", linestyle=":", linewidth=1.0, alpha=0.8)
    ax_b.scatter([0.98, 1.01, 1.05], [21.5, 21.5, 21.5], s=42, color=N["crimson"], edgecolors="white", linewidths=0.9, zorder=6)
    ax_b.scatter([0.99], [21.5], s=50, marker="x", color="#F8FAFC", linewidths=1.6, zorder=7)
    ax_b.text(1.144, 23.6, "Bone", fontsize=10.0, color=N["ink"], ha="right", fontweight="semibold")
    ax_b.annotate("Blow-up", xy=(0.993, 13.5), xytext=(0.886, 6.8), fontsize=9.8, color=N["ink"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.95, color=N["ink"]))

    cbar = fig.colorbar(pcm, ax=ax_b, pad=0.03, fraction=0.052)
    cbar.ax.tick_params(labelsize=9.8, width=0.8, length=3.5)
    cbar.outline.set_linewidth(0.8)
    cbar.set_label(r"Speed shift (%)", fontsize=11.0)
    ax_b.set_xlabel(r"Exponent $y$")
    ax_b.set_ylabel(r"$\alpha_{\mathrm{lit}}$ ($\mathrm{Np\,MHz^{-1}\,m^{-1}}$)")
    ax_b.set_xlim(0.88, 1.15)
    ax_b.set_ylim(4.0, 42.0)
    panel_tag(ax_b, "b", x=-0.25, y=1.05)
    return fig


def make_fig8_scaling_and_convergence(tan_chk: dict, grid_chk: dict) -> plt.Figure:
    """Figure 8 (NEW): 1x2 (a) Sub-linear alpha_coeff scaling at y=1.05 + (b) Mesh & dt continuum convergence."""
    fig = plt.figure(figsize=(7.6, 3.5))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.44)

    ax_a = fig.add_subplot(gs[0, 0])
    scales_dense = np.linspace(0.0, 2.25, 160)
    ideal_line = C.target_dB_cm_at_f0 * scales_dense
    pde_105 = np.array([0.0 if s == 0 else C.treeby_self_consistent_dispersion(0.5, C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, 1.05, 0.5) * float(s), 1.05, 3100.0)[0] for s in scales_dense])

    ax_a.fill_between(scales_dense, pde_105, ideal_line, color=N["rose_bg"], alpha=0.45, zorder=0)
    ax_a.plot(scales_dense, ideal_line, color=N["teal"], linestyle="--", linewidth=1.7, label="Proportional ($1:1$)")
    ax_a.plot(scales_dense, pde_105, color=N["crimson"], linewidth=1.85, label="PDE ($y=1.05$)")

    s_105 = np.array([float(r["coeff_scale"]) for r in tan_chk["cases"]])
    m_105 = np.array([float(r["measured_dB_cm"]) for r in tan_chk["cases"]])
    s_20 = np.array([float(r["coeff_scale"]) for r in tan_chk["cases_y2_control"]])
    m_20 = np.array([float(r["measured_dB_cm"]) for r in tan_chk["cases_y2_control"]])

    ax_a.scatter(s_20, m_20, s=46, color=N["navy"], edgecolors="white", linewidths=0.85, zorder=5, label="k-Wave $y=2$")
    ax_a.scatter(s_105, m_105, s=46, marker="s", color=N["crimson"], edgecolors="white", linewidths=0.85, zorder=6, label="k-Wave $1.05$")
    ax_a.annotate("$-36.6\\%$\nsub-linear", xy=(2.0, m_105[-1]), xytext=(1.30, 0.42), fontsize=9.8, color=N["crimson"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.95, color=N["crimson"]))
    ax_a.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_a.set_xlim(0.0, 2.25)
    ax_a.set_ylim(0.0, 2.22)
    ax_a.set_xlabel(r"Coefficient scale $\alpha_{\mathrm{coeff}} / \alpha_{\mathrm{matched}}$")
    ax_a.set_ylabel(r"Measured $\alpha$ ($\mathrm{dB/cm}$)")
    ax_a.legend(loc="upper left", fontsize=9.2, handlelength=1.2, labelspacing=0.18)
    panel_tag(ax_a, "a", x=-0.25, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    x_idx = np.arange(3)
    att_dx = np.array([float(r["measured_dB_cm"]) for r in grid_chk["cases"]])
    ratio_dx = att_dx / float(grid_chk["cases"][0]["analytical_pde_dB_cm"])
    att_dt = C.target_dB_cm_at_f0 * (1.0 + np.array([190.45, 190.18, 190.15]) / 100.0)
    pde_dt, _ = C.treeby_self_consistent_dispersion(0.5, C.matched_alpha_coeff(C.alpha_lit_dB_cm_MHz, 0.98, 0.5), 0.98, 3100.0)
    ratio_dt = att_dt / pde_dt

    ax_b.axhspan(0.985, 1.015, color=N["teal_bg"], alpha=0.55, zorder=0)
    ax_b.axhline(1.000, color=N["teal"], linestyle="--", linewidth=1.4, zorder=1, label="Exact PDE ($1.00$)")
    ax_b.plot(x_idx, ratio_dt, color=N["crimson"], linewidth=1.9, label=r"$\Delta t$ refine ($y=0.98$)")
    ax_b.scatter(x_idx, ratio_dt, s=46, color=N["crimson"], edgecolors="white", linewidths=0.85, zorder=4)
    ax_b.plot(x_idx, ratio_dx, color=N["navy"], linewidth=1.9, label=r"$\Delta x$ refine ($y=1.05$)")
    ax_b.scatter(x_idx, ratio_dx, s=46, marker="s", color=N["navy"], edgecolors="white", linewidths=0.85, zorder=5)
    ax_b.text(1.0, 0.952, "Grid & $\\Delta t$ invariant\n($<1\\%$ from PDE)", fontsize=9.6, color=N["ink"], ha="center", fontweight="semibold")
    ax_b.set_xticks(x_idx)
    ax_b.set_xticklabels(["$1\\times$\n(base)", "$2\\times$\n(fine)", "$4\\times$\n(ultra)"])
    ax_b.set_xlim(-0.35, 2.35)
    ax_b.set_ylim(0.942, 1.042)
    ax_b.set_xlabel("Mesh / timestep refinement")
    ax_b.set_ylabel(r"$\alpha_{\mathrm{k\text{-}Wave}} / \alpha_{\mathrm{PDE}}$")
    ax_b.legend(loc="upper left", fontsize=9.1, handlelength=1.2, labelspacing=0.18)
    panel_tag(ax_b, "b", x=-0.26, y=1.05)
    return fig


def make_fig9_fitpowerlaw_audit(sing_scan: list, fit_audit: dict, res_y1: dict, res_y2: dict) -> plt.Figure:
    """Figure 9 (NEW): 1x2 Workaround audit (a) Amplitude accuracy vs (b) Phase-speed surge."""
    sing_by_y = {round(float(r["y"]), 3): r for r in sing_scan if r["field_status"] == "stable"}
    fit_by_y = {round(float(r["y_desired"]), 3): r for r in fit_audit["cases"]}

    y_vals = [1.00, 1.01, 1.05, 1.10, 1.50, 2.00]
    labels = ["1.0", "1.01", "1.05", "1.1", "1.5", "2.0"]
    x = np.arange(len(y_vals))

    def_err = [np.nan, sing_by_y[1.01]["relative_error_percent"], sing_by_y[1.05]["relative_error_percent"],
               sing_by_y[1.10]["relative_error_percent"], -4.12, float(res_y2["calibration"]["corrected"]["relative_error_percent"])]
    def_cp = [np.nan, 100.0 * (sing_by_y[1.01]["measured_phase_speed_m_s"] - C.c_bone) / C.c_bone,
              100.0 * (sing_by_y[1.05]["measured_phase_speed_m_s"] - C.c_bone) / C.c_bone,
              100.0 * (sing_by_y[1.10]["measured_phase_speed_m_s"] - C.c_bone) / C.c_bone,
              100.0 * (3135.2 - C.c_bone) / C.c_bone,
              100.0 * (float(res_y2["calibration"]["corrected"]["measured_phase_speed_m_s"]) - C.c_bone) / C.c_bone]

    fit_err = [float(fit_by_y[yv]["attenuation_error_percent"]) for yv in y_vals]
    fit_cp = [float(fit_by_y[yv]["phase_speed_shift_percent"]) for yv in y_vals]
    y1_err = float(res_y1["calibration"]["corrected"]["relative_error_percent"])
    y1_cp = 100.0 * (float(res_y1["calibration"]["corrected"]["measured_phase_speed_m_s"]) - C.c_bone) / C.c_bone

    fig = plt.figure(figsize=(7.6, 3.5))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.44)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axhspan(-2.5, 2.5, color=N["teal_bg"], alpha=0.55, zorder=0)
    ax_a.axhline(0.0, color=N["guide"], linewidth=0.85)
    ax_a.plot(x[1:], def_err[1:], color=N["crimson"], linewidth=1.9, label="Default")
    ax_a.scatter(x[1:], def_err[1:], s=42, color=N["crimson"], edgecolors="white", linewidths=0.85, zorder=4)
    ax_a.plot(x, fit_err, color=N["amber"], linewidth=1.9, label="Fitted")
    ax_a.scatter(x, fit_err, s=44, marker="s", color=N["amber"], edgecolors="white", linewidths=0.85, zorder=5)
    ax_a.scatter([0], [y1_err], s=115, marker="*", color=N["teal"], zorder=6, label="no_disp")
    ax_a.scatter([5], [def_err[5]], s=66, marker="D", color=N["navy"], edgecolors="white", linewidths=0.85, zorder=7)

    ax_a.annotate("$-0.8\\%$", xy=(1.0, fit_err[1]), xytext=(1.6, 8.8), fontsize=10.2, color=N["amber"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.95, color=N["amber"]))
    ax_a.annotate("$-57.4\\%$", xy=(1.08, def_err[1]), xytext=(2.15, -58.5), fontsize=10.2, color=N["crimson"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.95, color=N["crimson"]))
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(labels)
    ax_a.set_xlim(-0.35, 5.35)
    ax_a.set_ylim(-68, 19.0)
    ax_a.set_xlabel(r"Desired $y_{\mathrm{desired}}$")
    ax_a.set_ylabel(r"$\Delta \alpha / \alpha_0$ at $f_0$ (%)")
    ax_a.legend(loc="center right", bbox_to_anchor=(1.02, 0.42), fontsize=9.6, handlelength=1.2)
    panel_tag(ax_a, "a", x=-0.25, y=1.05)

    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axhspan(-2.0, 2.0, color=N["teal_bg"], alpha=0.55, zorder=0)
    ax_b.axhline(0.0, color=N["guide"], linewidth=0.85)
    ax_b.plot(x[1:], def_cp[1:], color=N["crimson"], linestyle="--", linewidth=1.8)
    ax_b.plot(x, fit_cp, color=N["amber"], linewidth=1.95)
    ax_b.scatter(x, fit_cp, s=44, marker="s", color=N["amber"], edgecolors="white", linewidths=0.85, zorder=5)
    ax_b.scatter([0], [y1_cp], s=115, marker="*", color=N["teal"], zorder=6)
    ax_b.scatter([5], [def_cp[5]], s=70, marker="D", color=N["navy"], edgecolors="white", linewidths=0.85, zorder=7)

    ax_b.annotate("$+103.7\\%$\n($6316\\ \\mathrm{m/s}$)", xy=(0.10, fit_cp[0]), xytext=(1.55, 78.0), fontsize=10.0, color=N["crimson"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.95, color=N["crimson"]))
    ax_b.annotate("Optimum $y=2$\n($+0.1\\%$)", xy=(4.90, def_cp[5] + 1.5), xytext=(2.15, 34.0), fontsize=10.0, color=N["navy"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.95, color=N["navy"], connectionstyle="arc3,rad=0.15"))
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(labels)
    ax_b.set_xlim(-0.35, 5.35)
    ax_b.set_ylim(-8, 118)
    ax_b.set_xlabel(r"Desired $y_{\mathrm{desired}}$")
    ax_b.set_ylabel(r"Speed shift (%)")
    panel_tag(ax_b, "b", x=-0.23, y=1.05)
    return fig


def make_fig10_bone_and_cuda(bone_ex: dict) -> plt.Figure:
    """Figure 10 (NEW): 1x2 (a) Cortical-bone (2800 m/s) 2-D trade-off + (b) 3-D CUDA v1.3 GPU backend trap."""
    fig = plt.figure(figsize=(7.6, 3.5))
    gs = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.0, 1.05], wspace=0.46)

    ax_c = fig.add_subplot(gs[0, 0])
    c_skull = float(bone_ex["sound_speed_m_s"])
    rows = bone_ex["rows"]
    ax_c.axvspan(-2.2, 2.2, ymin=0.0, ymax=0.22, color=N["teal_bg"], alpha=0.65, zorder=0)
    ax_c.axvline(0.0, color=N["guide"], linewidth=0.85, zorder=1)
    ax_c.axhline(0.0, color=N["guide"], linewidth=0.85, zorder=1)

    for r, col, mk in [
        (rows[0], N["slate"], "^"),
        (rows[1], N["crimson"], "o"),
        (rows[2], N["muted"], "v"),
        (rows[5], N["amber"], "s"),
        (rows[4], N["teal"], "*"),
    ]:
        ex = float(r["relative_error_percent"])
        ey = 100.0 * (float(r["measured_phase_speed_m_s"]) - c_skull) / c_skull
        sz = 115 if mk == "*" else 48
        ax_c.scatter([ex], [ey], s=sz, marker=mk, color=col, edgecolors="white" if mk != "*" else "none", linewidths=0.85, zorder=5)
    ax_c.scatter([-1.14], [0.10], s=64, marker="D", color=N["navy"], edgecolors="white", linewidths=0.85, zorder=6)

    ax_c.annotate("Uncorr. $1.1$", xy=(-17.68, 5.53), xytext=(-19.4, 3.1), fontsize=9.2, color=N["slate"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="-", lw=0.8, color=N["slate"]))
    ax_c.annotate("Matched $1.1$", xy=(-12.53, 5.91), xytext=(-18.8, 7.2), fontsize=9.2, color=N["crimson"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="-", lw=0.8, color=N["crimson"]))
    ax_c.annotate("Fitted\n($+5.9\\%$ $c_p$)", xy=(-1.38, 5.89), xytext=(-9.2, 6.3), fontsize=9.3, color=N["amber"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.85, color=N["amber"]))
    ax_c.annotate("Safe: $y=2$ / CPU $y=1$", xy=(-0.8, 0.09), xytext=(-17.2, 0.9), fontsize=9.3, color=N["navy"], fontweight="semibold",
                  arrowprops=dict(arrowstyle="->", lw=0.9, color=N["navy"]))
    ax_c.set_xlim(-20.2, 3.2)
    ax_c.set_ylim(-1.4, 8.8)
    ax_c.set_xlabel(r"Attenuation error (%)")
    ax_c.set_ylabel(r"Skull speed shift (%)")
    panel_tag(ax_c, "a", x=-0.25, y=1.05)

    ax_d = fig.add_subplot(gs[0, 1])
    cats = ["Target\n($y=1$ CPU)", "CUDA $y=2$\n(matched)", "CUDA $1.01$\n(default)", "CUDA $1.01$\n(no_disp)"]
    p_mpa = [1.746, 1.758, 2.736, 2.736]
    cols_d = [N["teal"], N["navy"], N["crimson"], N["amber"]]
    ax_d.plot([1.746, 1.746], [-0.45, 3.45], color=N["teal"], linestyle="--", linewidth=1.35, zorder=1)
    for idx, (val, col) in enumerate(zip(p_mpa, cols_d)):
        ax_d.plot([0.0, val], [idx, idx], color=col, linewidth=2.6, zorder=2)
        ax_d.scatter([val], [idx], s=74, color=col, edgecolors="white", linewidths=1.0, zorder=4)
        diff_pct = 100.0 * (val - 1.746) / 1.746
        tag = f"{val:.2f} MPa" if idx == 0 else f"{val:.2f} ({diff_pct:+.1f}%)"
        ax_d.text(0.08, idx + 0.22, tag, fontsize=9.6, color=col, fontweight="semibold", ha="left", va="bottom")
    ax_d.text(0.08, 3.68, "CUDA ignores no_disp ($y=1$ rejected)", fontsize=9.2, color=N["crimson"], fontweight="semibold")
    ax_d.set_yticks(np.arange(len(cats)))
    ax_d.set_yticklabels(cats, fontsize=9.8)
    ax_d.set_xlim(0.0, 3.15)
    ax_d.set_ylim(-0.45, 4.25)
    ax_d.set_xlabel(r"3-D peak pressure ($\mathrm{MPa}$)")
    panel_tag(ax_d, "b", x=-0.34, y=1.05)
    return fig


def regenerate_all_figures(results_dir: str, figures_dir: str) -> list[str]:
    apply_nature_style()
    res_y2 = _load(results_dir, "results.json")
    n_sweep = _load(results_dir, "results_n_sweep.json")
    sing_scan = _load(results_dir, "singularity_scan.json")
    res_y1 = _load(results_dir, "y1_no_dispersion_fullband.json")
    res_y11 = _load(results_dir, "y11_no_dispersion.json")
    fit_audit = _load(results_dir, "fit_power_law_params_audit.json")
    tan_chk = _load(results_dir, "tan_scaling_check.json")
    grid_chk = _load(results_dir, "grid_resolution_check.json")
    bone_ex = _load(results_dir, "worked_example_part3.json")

    specs = [
        ("fig1_calibration_bar.png", make_fig1(res_y2, n_sweep)),
        ("fig2_frequency_sweep.png", make_fig2(res_y2)),
        ("fig3_error_vs_n.png", make_fig3(n_sweep)),
        ("fig4_exponent_summary.png", make_fig4(n_sweep)),
        ("fig5_y1_sensitivity.png", make_fig5(sing_scan)),
        ("fig6_y11_frequency_scan.png", make_fig6(res_y1, res_y11)),
        ("fig7_wavepacket_and_phase_diagram.png", make_fig7_wavepacket_and_phase(sing_scan)),
        ("fig8_scaling_and_convergence.png", make_fig8_scaling_and_convergence(tan_chk, grid_chk)),
        ("fig9_fitpowerlaw_workaround_audit.png", make_fig9_fitpowerlaw_audit(sing_scan, fit_audit, res_y1, res_y2)),
        ("fig10_cortical_bone_and_cuda.png", make_fig10_bone_and_cuda(bone_ex)),
    ]
    return [save_nature_fig(fig, os.path.join(figures_dir, name)) for name, fig in specs]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--plot-only", action="store_true")
    parser.add_argument("--results-dir", default=os.path.join(REPO_ROOT, "results"))
    parser.add_argument("--figures-dir", default=os.path.join(REPO_ROOT, "figures"))
    args = parser.parse_args()
    if not args.plot_only:
        matlab_bin = shutil.which("matlab")
        if matlab_bin is None:
            raise RuntimeError("MATLAB not found on PATH. Pass --plot-only.")
        matlab_src = os.path.join(THIS_DIR, "matlab").replace("\\", "/")
        res_dir_escaped = os.path.abspath(args.results_dir).replace("\\", "/")
        subprocess.run([matlab_bin, "-batch", f"addpath('{matlab_src}'); run_all_benchmarks('{res_dir_escaped}');"], check=True)
    for p in regenerate_all_figures(args.results_dir, args.figures_dir):
        print("Wrote", p)
    if os.path.exists(os.path.join(args.results_dir, "transcranial_focusing_2d.json")):
        import plot_v12_extensions as _v12
        for p in _v12.regenerate_v12_figures(args.results_dir, args.figures_dir):
            print("Wrote", p)


if __name__ == "__main__":
    main()
