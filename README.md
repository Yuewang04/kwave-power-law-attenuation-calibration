# kwave-power-law-attenuation-calibration

[中文 README](README_ZH.md)

[Experimental report (PDF)](report.pdf). LaTeX source: [`report.tex`](report.tex); rebuild with `pdflatex report.tex`, three passes.

> **Key idea:** Correctly converting a literature attenuation coefficient to k-Wave's power-law parameterization is only the prerequisite—near the dispersion pole $y=1$, k-Wave's first-order fractional-Laplacian state equation exhibits large analytical attenuation distortion, unphysical phase-speed increase ($c_p > c_0$) or severe slowing ($c_p < c_0$), and unconditional Hadamard elliptic blow-up. This project audits both parameter transfer and solver physics end-to-end.

![MATLAB R2026a](https://img.shields.io/badge/MATLAB-R2026a-e86e05) ![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776ab) [![CI](https://github.com/Yuewang04/kwave-power-law-attenuation-calibration/actions/workflows/reproduce.yml/badge.svg)](https://github.com/Yuewang04/kwave-power-law-attenuation-calibration/actions/workflows/reproduce.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-2ea44f)](LICENSE) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.23804833-1073B1?logo=doi&logoColor=white)](https://doi.org/10.5281/zenodo.23804833)

## Contents

- [TL;DR](#tldr)
- [v1.1.0 & v1.2.0 Scientific Revisions](#v110--v120-scientific-revisions)
- [Quick guidance: which y should I use?](#quick-guidance-which-y-should-i-use)
- [Analytical theory: parameter transfer and fractional-Laplacian dispersion](#analytical-theory-parameter-transfer-and-fractional-laplacian-dispersion)
- [Part 1: Reference-frequency calibration and exponent sweep](#part-1-reference-frequency-calibration-and-exponent-sweep)
- [Part 2: Near-y=1 dispersion distortion, scaling, and Hadamard blow-up](#part-2-near-y1-dispersion-distortion-scaling-and-hadamard-blow-up)
- [Part 3: Audit of k-Wave workarounds (`fitPowerLawParams`, `no_dispersion`, CUDA)](#part-3-audit-of-k-wave-workarounds-fitpowerlawparams-no_dispersion-cuda)
- [Part 4: Transcranial focusing, broadband causality, CT voxel stability & ecosystem](#part-4-transcranial-focusing-broadband-causality-ct-voxel-stability--ecosystem)
- [Conclusion](#conclusion)
- [Reproduction](#reproduction)
- [Limitations](#limitations)
- [Author & Citation](#author)
- [References](#references)

## TL;DR

- **Prerequisite (Reference-Frequency Parameter Transfer at $y=2$):** Copying a linear literature coefficient ($y=1$, `1.8675 dB/(cm·MHz)`) directly into k-Wave's quadratic $y=2$ model biases simulated attenuation at $0.5\text{ MHz}$ by **−50.24%**. Rescaling via $\alpha_{\mathrm{coeff}}(y)=\alpha_{\mathrm{lit}} f_0^{1-y}$ (`f0` in MHz) matches the linear target at $f_0$ and reduces the error to **−1.14%** ($R^2 = 0.999997$, $c_p = 3103.0\text{ m/s}$); away from $f_0$, the $y=2$ model still scales quadratically rather than linearly.
- **Near-$y=1$ Attenuation & Phase-Speed Distortion:** Under k-Wave's default dispersive mode, the fractional-Laplacian equation of state delivers the analytical attenuation $\alpha_{\mathrm{actual}}(\omega) = \alpha_0 \omega^y / [1 - (y+1)\alpha_0 c_0 \tan(\pi y/2)\omega^{y-1}]$. At $y=1.01$, k-Wave yields a **−57.37%** frequency-independent attenuation deficit across $0.2\text{--}1.0\text{ MHz}$ (analytical: **−57.58%**) *and* shifts phase speed by **+54.8%** ($c_p = 4797.9$ vs $3100\text{ m/s}$), matching the **+57%** excess peak pressure in the 3-D control. At $y=0.98$, attenuation jumps by **+190.45%** ($k_0$-perturbation analytical: **+201.51%**; exact self-consistent complex dispersion: **+191.77%**) while phase speed drops to $1818.7\text{ m/s}$.
- **Unconditional Hadamard Blow-Up at $y=0.99$:** When $1 - \eta k^{y-1} \le 0$ ($M(k_0) = -0.3505 < 0$ at $y=0.99$), the effective squared sound speed becomes negative and the wave equation turns Hadamard-elliptic. Both 1-D (**−9.44×10³⁰¹ Pa** across all frequencies $0.2\text{--}1.0\text{ MHz}$ and timesteps `dt, dt/2, dt/4`) and 3-D (**~10³⁰ Pa** in MATLAB and CUDA) explode unconditionally.
- **Workaround Audit (`fitPowerLawParams` vs `no_dispersion`):** k-Wave's built-in `fitPowerLawParams` restores attenuation amplitude near $y=1$ (−0.78% to −1.41% for $y_{\mathrm{desired}} \in [1.00, 1.10]$) **but preserves a +54.7% to +103.7% unphysical phase-speed increase relative to $c_0$** ($c_p = 4797\text{--}6316\text{ m/s}$) and still diverges at the default `makeTime(c0)` timestep for $y_{\mathrm{desired}} = 0.99$ (dispersive CFL violation from $c_p \approx 8946\text{ m/s}$). Exact $y=1$ with `no_dispersion` tracks the linear law over the full $0.2\text{--}1.0\text{ MHz}$ band (−0.16% to −1.59%, $c_p \approx 3103\text{ m/s}$) in MATLAB, but is rejected/ignored by the tested CUDA v1.3 binary.

<img src="figures/fig0_graphical_abstract.png" width="720" alt="Graphical abstract showing fractional-Laplacian pole regimes and cross-backend practitioner scorecard">

*Graphical Overview (`fig0`): Fractional-Laplacian dispersion pole at $y=1$ versus the dispersion-free $y=2$ reference anchor (a) and multi-physics / cross-backend compatibility scorecard (b).*

## v1.1.0 & v1.2.0 Scientific Revisions

Relative to v1.0.0, **v1.1.0** resolves every experimental and engineering limitation flagged during independent audit:
1. **Standard Interior-Source Setup (`180 µs`):** All 1-D benchmarks now place the source strictly inside the physical medium (`source_idx = 35`, 15 cells clear of the 20-point PML) and extend the record from $90\text{ µs}$ to **$180\text{ µs}$** so dispersively slowed packets ($c_p \approx 1767\text{ m/s}$ at $y=0.98$) clear all sensors without truncation (`y=0.98` updates from `+143.11%, R²=0.96` to `+190.45%, R²=0.999997`, matching analytical theory `+201.51%`).
2. **Correction of the v1.0.0 $y=0.99$ 1-D "Collapse" Erratum:** v1.0.0 recorded only signed positive `p_max` ($\max_t p$), which missed monotonic negative-going blow-up (`p_min = −8.96×10³⁰¹ Pa`) and left only $10^{-4}\text{ Pa}$ initial positive noise in `p_max`. Recording both `p_max` and `p_min` (`max(|p_max|, |p_min|)`) proves that 1-D and 3-D fail by the exact same Hadamard instability.
3. **Correction of the "Non-Exponential Scaling" Interpretation:** At $y=1.05$, doubling `alpha_coeff` scales attenuation sub-linearly (`0.4085, 0.7242, 1.1831 dB/cm`) **not** because decay is non-exponential ($R^2 \ge 0.999988$ throughout), but because $\alpha_0$ appears in the dispersion denominator $1 - (y+1)\alpha_0 c_0 \tan(\pi y/2)\omega^{y-1}$ (analytical predictions: `0.4102, 0.7316, 1.2028 dB/cm`).
4. **100% End-to-End Code Reproducibility:** All JSON files (including the previously unscripted `singularity_scan.json`, `tan_scaling_check.json`, `grid_resolution_check.json`, `y11_no_dispersion.json`, plus full-band `y=1`, Part 3, and `fitPowerLawParams` audits) are now generated directly by [`src/matlab/run_all_benchmarks.m`](src/matlab/run_all_benchmarks.m).

## Quick guidance: which y should I use?

| Route | Configuration | Amplitude at $f_0$ | Full-band ($0.2\text{--}1.0\text{ MHz}$) | Phase speed $c_p$ | CUDA v1.3 safety | Verdict |
|---|---|---|---|---|---|---|
| **Route A (Recommended)** | `y = 2`, default dispersion + `f0^(1-y)` | **−1.14%** | Quadratic $(f/f_0)^1$ (matched at $f_0$ only) | Exact (`3103 m/s`, $\tan(\pi)=0$) | Safe | **Default choice** for narrowband $f_0$-matched & GPU runs |
| **Route B** | `y = 1`, `alpha_mode = 'no_dispersion'` | **−0.49%** | **−0.16% to −1.59%** | Constant (`3103 m/s`, no KK) | **Rejected by CUDA v1.3** | MATLAB CPU narrowband/linear-band only |
| **Route C (Avoid)** | $y \in [0.80, 1.35] \setminus \{1\}$, default dispersion | **−57% to +190%**, or blow-up | Distorted | **1351–4798 m/s** | Blow-up at $y=0.99$; ignores `no_dispersion` | **Trap zone** — do not use |
| **Route D (`fitPowerLawParams`)** | Built-in optimizer near $y=1$ | **−0.78% to −1.41%** ($y \ge 1$) | Matched to target power | **+55% to +104% distortion**; default-`dt` CFL blow-up at $y=0.99$ | Same GPU trap | **Unsafe for phase-sensitive focusing** |

### Before/after code: matching the coefficient

```diff
 f0_MHz = 0.5;                 % MHz (do not use Hz here)
 lit_coeff = 1.867466;         % dB/(cm*MHz), 21.5 Np/(MHz*m), y=1 literature law
-medium.alpha_coeff = lit_coeff;                    % WRONG: copied directly
-medium.alpha_power = 2;
+y = 2;
+medium.alpha_coeff = lit_coeff * f0_MHz^(1-y);     % RIGHT: match at f0
+medium.alpha_power = y;
```

## Analytical theory: parameter transfer and fractional-Laplacian dispersion

### 1. Parameter matching at reference frequency $f_0$

Matching $\alpha_{\mathrm{kwave}}(f)=\alpha_{\mathrm{coeff}}(y)f^y$ to the linear law $\alpha_{\mathrm{lit}}(f)=\alpha_{\mathrm{lit,coeff}}f$ at $f_0$ (in **MHz**) gives:

$$
\alpha_{\mathrm{coeff}}(y)=\alpha_{\mathrm{lit,coeff}}f_0^{1-y},\qquad
\frac{\alpha_{\mathrm{kwave}}(f)}{\alpha_{\mathrm{lit}}(f)}=\left(\frac{f}{f_0}\right)^{y-1}.
$$

> **Broadband caveat:** This rescaling performs **reference-frequency matching at $f_0$**, not broadband equivalence. For $y=2$, attenuation matches the linear literature law at $f_0$ and deviates by a factor of $f/f_0$ away from $f_0$ (e.g., half the linear target at $0.5 f_0$ and twice at $2 f_0$). For broadband pulses whose spectral energy spans a wide band, the off-$f_0$ quadratic scaling must be taken into account.

### 2. Why default dispersion breaks near $y = 1$

In k-Wave's absorbing state equation (`kspaceFirstOrder1D.m` / `kspaceFirstOrder_createAbsorptionVariables.m`), pressure is updated via two fractional-Laplacian operators:

$$
p = c_0^2 \left[\rho_x - \tau (-\nabla^2)^{\frac{y}{2}-1}\frac{\partial \rho_x}{\partial t} - \eta (-\nabla^2)^{\frac{y-1}{2}}\rho_x\right],
\qquad
\tau = -2\alpha_0 c_0^{y-1},\quad
\eta = 2\alpha_0 c_0^y \tan\!\left(\frac{\pi y}{2}\right),
$$

where $\alpha_0 = \mathrm{db2neper}(\alpha_{\mathrm{coeff}}, y)$ (in `kspaceFirstOrder1D.m`, `+ absorb_tau` multiplies $\rho_0 \partial_x u_x = -\partial_t \rho_x$, so $-\tau > 0$ yields positive damping as in Treeby & Cox 2010, Eq. 20). Because $\tan(\pi y/2)$ has poles at odd integers ($y = 1, 3, \dots$), two exact analytical regimes govern the solver (Treeby & Cox 2010, 2014; `fitPowerLawParams.m`):

1. **Effective stiffness & Hadamard stability boundary:** In Fourier space, the dispersive stiffness multiplier is $M(k) = 1 - \eta k^{y-1}$. Whenever $M(k) \le 0$ (which occurs for $y < 1$ close enough to 1 that $\eta > 0$ exceeds $k^{1-y}$), $c_{\mathrm{eff}}^2 = c_0^2 M(k) \le 0$, turning the hyperbolic wave equation into an **elliptic Hadamard ill-posed PDE** with exponentially growing modes $\lambda_+ > 0$ regardless of timestep `dt`.
2. **Actual PDE attenuation & phase speed ($M(k) > 0$):**

$$
\alpha_{\mathrm{actual}}(\omega) = \frac{\alpha_0 \omega^y}{1 - (y+1)\alpha_0 c_0 \tan\!\left(\frac{\pi y}{2}\right)\omega^{y-1}},
\qquad
c_p(\omega) \approx c_0 \sqrt{1 - \eta k_0^{y-1}}.
$$

At $y=2$, $\tan(\pi) = 0 \implies \eta = 0$, so dispersion vanishes and the solver delivers $\alpha_0 \omega^2$ at $c_0$. Near $y = 1^+$, $\tan(\pi y/2) < 0$ makes the denominator $> 1$ (suppressing attenuation and driving an unphysical phase-speed increase $c_p > c_0$). Near $y = 1^-$, $\tan(\pi y/2) > 0$ makes the denominator $< 1$ (amplifying attenuation and slowing $c_p < c_0$) until $M(k) \le 0$ triggers exponential blow-up.

## Part 1: Reference-frequency calibration and exponent sweep

Homogeneous 1-D MATLAB k-Wave setup: `alpha_lit = 1.867466 dB/(cm·MHz)` (`21.5 Np/(MHz·m)`), $f_0 = 0.5\text{ MHz}$ (target $0.9337\text{ dB/cm}$), $c_0 = 3100\text{ m/s}$, $\rho_0 = 2200\text{ kg/m}^3$, 18-cycle toneburst at `source_idx = 35` (`PML = 20`, `180 µs`), six sensors spanning $26\text{--}126\text{ mm}$ plus an adjacent $+0.5\text{ mm}$ phase-probe sensor.

| $y$ | $\alpha_{\mathrm{coeff}}$ | Cal. Error (%) | $R^2$ | Measured $c_p$ (m/s) | Status |
|---:|---:|---:|---:|---:|---|
| 0.5 | 1.320498 | +0.73 | 0.999992 | 3069.5 | usable |
| 0.9 | 1.742408 | +13.11 | 0.999999 | 2887.1 | sensitivity |
| 1.0 | 1.867466 | −0.49 | 0.999999 | 3102.8 | `no_dispersion` |
| 1.05 | 1.933322 | −22.44 | 0.999988 | 3500.6 | sensitivity |
| 1.1 | 2.001501 | −13.21 | 0.999999 | 3303.5 | sensitivity |
| 1.5 | 2.640996 | −4.12 | 0.999999 | 3135.2 | usable |
| **2.0** | **3.734933** | **−1.14** | **0.999997** | **3103.0** | **usable (uncorrected: −50.24%)** |
| 2.1 | 4.003002 | −0.50 | 0.999998 | 3097.9 | usable |
| 2.5 | 5.281992 | +3.85 | 0.999990 | 3069.7 | usable |
| 3.0 | — | — | — | — | rejected (`0 < y < 3`) |

<img src="figures/fig1_calibration_bar.png" width="540" alt="Bar chart comparing uncorrected, corrected, and target attenuation at 0.5 MHz">

*Figure 1. Calibration at 0.5 MHz ($y=2$): uncorrected (`−50.24%`) vs. reference-frequency matched (`−1.14%`) vs. target (`0.9337 dB/cm`).*

<img src="figures/fig2_frequency_sweep.png" width="540" alt="Attenuation versus frequency showing corrected y=2 model and literature target">

*Figure 2. Corrected $y=2$ model matches the linear target at $f_0 = 0.5\text{ MHz}$ and scales quadratically away from $f_0$.*

<img src="figures/fig3_error_vs_n.png" width="560" alt="Measured and theoretical relative attenuation errors across frequencies and exponents">

*Figure 3. Systematic scan points (`0.5, 1.5, 2, 2.1, 2.5`) follow the ideal power-law ratio $(f/f_0)^{y-1}-1$, whereas near-$y=1$ points (`0.9, 1.05, 1.1`) systematically deviate due to the dispersion denominator.*

<img src="figures/fig4_exponent_summary.png" width="540" alt="Exponent summary showing systematic trend and near-y=1 sensitivity dip">

*Figure 4. Relative error evaluated at 1.0 MHz across exponents.*

## Part 2: Near-y=1 dispersion distortion, scaling, and Hadamard blow-up

<img src="figures/fig5_y1_sensitivity.png" width="580" alt="Calibration error versus exponent showing close agreement with Treeby analytical PDE theory and Hadamard blow-up zone">

<img src="figures/fig7_wavepacket_and_phase_diagram.png" width="680" alt="Wavepacket arrival advance and 2D dispersion phase diagram">

*Figure 5 (above) & Figure 7 (below): Coupled pole across $y \in [0.75, 1.35]$, wavepacket phase advance ($\Delta t = -9.8\ \mu\mathrm{s}$ at $x=86\text{ mm}$), and 2-D $(y,\alpha_{\mathrm{lit}})$ phase diagram. Measured k-Wave errors (red dots) track the analytical Treeby & Cox (2014) PDE curve (blue dashed) across both sides of the $y=1$ pole. At $y=0.984$ (open circle, $R^2=0.70$), $+514\%$ theoretical attenuation (~72 dB loss over 126 mm) hits the dynamic-range floor. At $y=0.99$ (shaded orange band), $M(k_0)=-0.3505 < 0$ triggers Hadamard blow-up (`|p| = 9.44×10³⁰¹ Pa`).*

### 1. Multi-frequency invariance & Hadamard blow-up verification

Scanning $f \in [0.2, 1.0]\text{ MHz}$ confirms the analytical predictions across the band (`results/near_y_frequency_y*.json` and `results/controls_y098.json`):

- **$y = 1.01$ (`M(k0) = +2.35 > 0`):** Attenuation deficit stays flat at **−56.71% to −58.38%** across $0.2\text{--}1.0\text{ MHz}$ ($R^2 = 0.974\text{--}0.99993$; analytical: **−57.45% to −57.74%**), with an unphysical phase-speed increase to **$c_p = 4689\text{--}4798\text{ m/s}$** relative to $c_0 = 3100\text{ m/s}$ (analytical: $4752.7\text{ m/s}$ at $0.5\text{ MHz}$).
- **$y = 1.02$ (`M(k0) = +1.68 > 0`):** Attenuation deficit is **−40.71% to −43.88%** ($R^2 \ge 0.99996$; analytical: **−40.05% to −41.19%**), with $c_p = 3934\text{--}4032\text{ m/s}$.
- **$y = 0.98$ (`M(k0) = +0.325 > 0`):** Attenuation rises to **+190.45%** at $0.5\text{ MHz}$ ($R^2 = 0.999997$) and phase speed slows to **$c_p = 1818.7\text{ m/s}$**. Solving the full self-consistent complex dispersion relation $c_0^2 k^2 [1 - \eta k^{y-1} - i\omega \tau k^{y-2}] = \omega^2$ (under $e^{i(\omega t - kx)}$) yields **+191.77%** ($2.7243\text{ dB/cm}$, $c_p = 1787.3\text{ m/s}$), accounting for the slight overprediction of the first-order $k_0 = \omega/c_0$ denominator (**+201.51%**, $1767.0\text{ m/s}$). Timestep refinement (`dt, dt/2, dt/4`) leaves peak error unchanged (`+190.45%, +190.18%, +190.15%`, $R^2 = 1.0000$) and agrees with gated FFT spectral fits (`+171.3%` to `+172.6%`).
- **$y = 0.99$ (`M(k0) = −0.3505 < 0`):** Unconditional Hadamard blow-up across all 7 frequencies ($|p|_{\max} = 5.9\times 10^{301}\text{ to }9.4\times 10^{301}\text{ Pa}$) and all timesteps `dt, dt/2, dt/4` (`9.44e301, 5.99e301, 6.15e301 Pa`), with `p_min_neg = -8.96e301 Pa` and `p_max_pos = +1.03e-4 Pa` at sensor 1.

<img src="figures/fixed_500khz_error_vs_y.png" width="560" alt="Fixed 500 kHz error versus y compared against analytical PDE theory without cross-singularity lines">

<img src="figures/other_frequencies_error_vs_y.png" width="600" alt="Fixed-frequency y scans across 0.2 to 1.0 MHz with diverged y=0.99 excluded">

<img src="figures/near_y1_frequency_error.png" width="560" alt="Near-y=1 stable exponents across frequency">

### 2. Nonlinear scaling with `alpha_coeff` and grid convergence (`y = 1.05`)

Scaling `alpha_coeff` by `0.5×, 1×, 2×` at $y=1.05$ (`results/tan_scaling_check.json`) demonstrates why the error is **not** a fixed percentage bias:

| Exponent | Scale | $\alpha_{\mathrm{coeff}}$ | Ideal power law (dB/cm) | Measured k-Wave (dB/cm) | Analytical PDE (dB/cm) | $R^2$ |
|---|---:|---:|---:|---:|---:|---:|
| $y=1.05$ | 0.5× | 0.966661 | 0.4669 | 0.4085 (−12.50%) | 0.4102 (−12.14%) | 0.999994 |
| $y=1.05$ | 1.0× | 1.933322 | 0.9337 | 0.7242 (−22.44%) | 0.7316 (−21.65%) | 0.999988 |
| $y=1.05$ | 2.0× | 3.866644 | 1.8675 | 1.1831 (−36.65%) | 1.2028 (−35.59%) | 0.999999 |
| $y=2.00$ (control) | 0.5 / 1 / 2× | 1.867–7.470 | 0.467 / 0.934 / 1.867 | 0.465 / 0.923 / 1.824 | 0.467 / 0.934 / 1.867 | $\ge 0.999989$ |

Spatial decay remains strictly exponential ($R^2 \ge 0.999988$); the sub-linear scaling comes directly from $\alpha_0$ appearing in the fractional-Laplacian dispersion denominator. Grid refinement at $y=1.05$ (`dx = 0.5, 0.25, 0.125 mm`, `results/grid_resolution_check.json`) yields `−22.44%, −22.36%, −22.27%`, confirming it is a continuum PDE effect rather than a spatial discretization artifact.

<img src="figures/fig8_scaling_and_convergence.png" width="680" alt="Sub-linear scaling with alpha_coeff and mesh/timestep convergence">

## Part 3: Audit of k-Wave workarounds (`fitPowerLawParams`, `no_dispersion`, CUDA)

### 1. Does k-Wave's `fitPowerLawParams` solve the near-$y=1$ problem?

k-Wave provides `fitPowerLawParams(a0, y, c0, f_min, f_max)` to invert the dispersion denominator numerically (`results/fit_power_law_params_audit.json`, $c_0 = 3100\text{ m/s}$, band $0.2\text{--}1.0\text{ MHz}$):

| Desired $y$ | Fitted $(\alpha_0, y_{\mathrm{fit}})$ | Field status | Attenuation error at $f_0$ | Measured $c_p$ (m/s) | Phase-speed distortion |
|---:|---|---|---:|---:|---:|
| 0.99 | `(15.7517, 1.0154)` | **diverged (default `dt`)** | — | — | **Unusable (CFL blow-up; $c_p \approx 8946\text{ m/s}$)** |
| 1.00 | `(8.0416, 1.0178)` | stable | −1.41% | **6315.6** | **+103.7%** |
| 1.01 | `(4.4853, 1.0237)` | stable | −0.78% | **4796.5** | **+54.7%** |
| 1.05 | `(2.4935, 1.0640)` | stable | −1.23% | **3499.7** | **+12.9%** |
| 1.10 | `(2.3065, 1.1144)` | stable | −1.23% | **3302.7** | **+6.5%** |
| 1.50 | `(2.7385, 1.5149)` | stable | −1.66% | 3134.6 | +1.1% |
| 2.00 | `(3.7349, 2.0000)` | stable | −1.14% | 3103.0 | +0.1% |

**Key finding:** `fitPowerLawParams` rescues **amplitude** for $y \ge 1$, **but leaves a +55% to +104% unphysical phase-speed increase relative to $c_0$** near $y=1$. Note why $y_{\mathrm{desired}} = 0.99$ diverges here: unlike raw $y = 0.99$ ($M(k_0) = -0.3505 < 0$, unconditional Hadamard blow-up at all timesteps), `fitPowerLawParams` maps across the pole to `(15.7517, 1.0154)` where $M(k_0) = +8.33 > 0$ is PDE-well-posed, but its extreme phase speed ($c_p \approx 8946\text{ m/s} \approx 2.89 c_0$) drives the effective Courant number under `makeTime(c0)` (`CFL = 0.3`) to $\mathrm{CFL}_{\mathrm{eff}} \approx 0.87$, triggering explicit timestep instability (halving `dt` stabilizes amplitude at $\approx -2.4\%$ error while still leaving an unusable **+184%** phase-speed shift, $c_p \approx 8796\text{ m/s}$). For transcranial focusing, such skull sound-speed errors completely misplace the focal spot.

<img src="figures/fig9_fitpowerlaw_workaround_audit.png" width="680" alt="Audit of fitPowerLawParams amplitude vs phase-speed distortion">

### 2. Worked cortical-bone example (`c = 2800 m/s`, `rho = 1900 kg/m³`) & full-band `no_dispersion`

| Mode (`results/worked_example_part3.json`) | $\alpha_{\mathrm{coeff}}$ | $y$ | Attenuation (dB/cm) | Error vs target | Measured $c_p$ (m/s) |
|---|---:|---:|---:|---:|---:|
| Default dispersive, uncorrected | 1.867466 | 1.1000 | 0.7687 | −17.68% | 2954.9 |
| Default dispersive, $f_0$-matched | 2.001501 | 1.1000 | 0.8167 | −12.53% | 2965.4 |
| `no_dispersion`, uncorrected | 1.867466 | 1.1000 | 0.8665 | −7.20% | 2802.3 |
| `no_dispersion`, $f_0$-matched | 2.001501 | 1.1000 | 0.9283 | **−0.58%** | 2802.5 |
| `no_dispersion`, exact linear | 1.867466 | 1.0000 | 0.9288 | **−0.53%** | 2802.5 |
| Default dispersive + `fitPowerLawParams` | 2.276734 | 1.1130 | 0.9208 | −1.38% | 2964.9 (+5.9%) |

<img src="figures/fig6_y11_frequency_scan.png" width="560" alt="Frequency scan comparing y=1.0 and y=1.1 under no_dispersion">

*Figure 6. Under `no_dispersion`, exact $y=1.0$ (`results/y1_no_dispersion_fullband.json`) tracks the linear target across $0.2\text{--}1.0\text{ MHz}$ (−0.16% to −1.59%, $c_p = 3100\text{--}3105\text{ m/s}$), whereas $y=1.1$ matches at $0.5\text{ MHz}$ (−0.58%) and diverges at the band edges (−8.9% at 0.2 MHz, +5.4% at 1.0 MHz).*

### 3. CUDA v1.3 backend control (`results/cuda_y1_backend_control_20260914.json`)

In an isolated 3-D homogeneous control ($48 \times 20 \times 20$, $c=2800\text{ m/s}$, k-Wave 1.4.1 wrapper + `kspaceFirstOrder-CUDA v1.3` on RTX 4090 D):
- `kspaceFirstOrder-CUDA v1.3` **rejected exact $y=1$** (`"Illegal value of alpha_power (may not equal to 1.0)."`).
- `kspaceFirstOrder-CUDA v1.3` **ignored `medium.alpha_mode = 'no_dispersion'`** (serialized HDF5 payloads and output fields were bitwise identical between `default` and `no_dispersion`), leaving `y=1.01` with a **+56.7%** peak-pressure excess (`2.736 MPa` vs `1.746 MPa`) and `y=0.99` blowing up to `1.09e30 Pa` across `CFL = 0.1, 0.05, 0.025`.

<img src="figures/fig10_cortical_bone_and_cuda.png" width="680" alt="Worked cortical-bone 2D trade-off and 3D CUDA v1.3 GPU backend trap">

## Part 4: Transcranial focusing, broadband causality, CT voxel stability & ecosystem

To move beyond 1-D homogeneous narrowband benchmarks, **v1.2.0** directly evaluates how near-$y=1$ dispersion errors propagate into heterogeneous transcranial focusing ([Aubry et al., 2022](https://doi.org/10.1121/10.0013426)), short broadband pulses ([Treeby & Cox, 2010](https://doi.org/10.1121/1.3377056)), multi-tissue CT skull maps ([Singh et al., 2024](https://doi.org/10.1038/s41598-024-51623-5)), and C++/Python backends (**solver provenance note:** Parts 1–3 use native MATLAB R2026a + RTX 4090 D `kspaceFirstOrder-CUDA v1.3` benchmarks; Part 4 datasets below are generated by the standalone clean-room Python staggered-grid k-space PSTD replica `src/run_v12_transcranial_and_broadband.py`, validated within `0.00%–0.14%` against MATLAB k-Wave 1.4.1, with native MATLAB script `src/matlab/run_transcranial_and_broadband_v12.m` included for local MATLAB re-verification; see `results/transcranial_focusing_2d.json`, `results/broadband_pulse_causality.json`, `results/multitissue_ct_stability.json`, `results/backend_ecosystem_matrix.json`).

### 1. Heterogeneous 2-D transcranial focusing & 1-D slab Fabry–Pérot transmission

Even when `fitPowerLawParams` calibrates infinite-medium bulk attenuation to within $1.4\%$, placing a curved $6.5\text{ mm}$ cortical skull cap ($R_{\mathrm{outer}} = 72\text{ mm}$, $c_0 = 3100\text{ m/s}$, $\rho_0 = 2200\text{ kg/m}^3$) in water in front of a focused $0.5\text{ MHz}$ bowl transducer ($\mathrm{ROC} = 64\text{ mm}$, aperture $56\text{ mm}$) reveals severe heterogeneous distortion driven by three coupled interface effects: (i) inflated skull impedance $Z_{\mathrm{eff}} = \rho_0 c_p$, (ii) shifted Fabry–Pérot slab resonances ($d / \lambda_p$), and (iii) unphysical critical-angle cutoff ($\theta_c = \arcsin(c_{\mathrm{water}}/c_p)$ drops from $28.9^\circ$ to $18.2^\circ$ at $c_p = 4797\text{ m/s}$ and $13.7^\circ$ at $c_p = 6316\text{ m/s}$).

| Configuration (`0.5 MHz`, `6.5 mm` skull) | 1-D slab $|T|$ (err vs exact `0.7510`) | 2-D focus $z_{\mathrm{foc}}$ (mm) | Axial focal shift $\Delta z$ | 2-D focal peak (MPa) | Focal peak error | Target phase error |
|---|---:|---:|---:|---:|---:|---:|
| CPU Ref (`y = 1`, `no_dispersion`) | 0.7378 (−1.76%) | 71.62 | 0.00 mm | 1.000 | 0.0% (ref) | 0.0° |
| **Route A (`y = 2`, $f_0$-matched)** | **0.7520 (+0.13%)** | **71.64** | **+0.02 mm** | **1.017** | **+1.7%** | **−0.9°** |
| Dispersive `y = 1.01` | 0.3050 (−59.39%) | 70.32 | −1.31 mm | 0.482 | −51.8% | +119.3° |
| `fitPowerLawParams` ($y_{\mathrm{des}} = 1.01$) | 0.2987 (**−60.23%**) | 70.62 | **−1.00 mm** | 0.467 | **−53.3%** | +120.7° |
| `fitPowerLawParams` ($y_{\mathrm{des}} = 1.00$) | 0.6764 (−9.93%) | 73.62 | **+2.00 mm** | 0.696 | **−30.4%** | −137.4° |

<img src="figures/fig11_transcranial_focusing_aberration.png" width="720" alt="2-D heterogeneous transcranial focusing pressure fields, axial profiles, and 1-D slab Fabry-Perot transmission">

*Figure 11. Heterogeneous transcranial benchmark (`0.5 MHz`, `6.5 mm` cortical skull in water). (a, b) 2-D pressure amplitude $|p(x,z)|$ (`jet(256)`) comparing Route A ($f_0$-matched $y=2$, $\Delta z = +0.02\text{ mm}$) against `fitPowerLawParams` ($y_{\mathrm{des}}=1.00$, $\Delta z = +2.00\text{ mm}$, $-30.4\%$ peak loss). (c) Post-skull axial beam profiles $|p(0,z)|$. (d) Normal-incidence 1-D slab transmission $|T(d_{\mathrm{skull}})|$ vs. exact viscoelastic 3-layer transfer matrix.*

### 2. Broadband short-pulse operating envelope & Kramers–Kronig causality

Benchmarking Gaussian tonebursts of $N_{\mathrm{cycles}} \in \{1.5, 2, 3, 5, 8, 12, 18\}$ against the exact causal Kramers–Kronig (KK) linear propagator ($1/c(\omega) = 1/c_0 - (2\alpha_0/\pi)\ln(|\omega|/\omega_0)$) defines quantitative pulse-length bounds:

- **Through a realistic `8.0 mm` human skull path:** Route A ($f_0$-matched $y=2$) keeps full-waveform $L_2$ error below **$2.5\%$** (and peak-envelope bias at **$-1.38\%$**) down to **3-cycle broadband pulses** ($-6\text{ dB}$ fractional bandwidth $75.2\%$), and within **$-2.69\%$** peak error even at **2 cycles** ($111.8\%$ bandwidth).
- **Through an extended `60.0 mm` pure-bone waveguide:** Off-$f_0$ quadratic $\omega^2$ roll-off in $y=2$ increases $L_2$ waveform distortion from $3.04\%$ ($18$ cycles) to $9.65\%$ ($5$ cycles) and $19.11\%$ ($2$ cycles, $-9.13\%$ peak), whereas `no_dispersion` ($y=1$) incurs an **$11.2\%$ to $12.8\%$ KK phase-lag waveform error** on $1.5\text{--}2$ cycle pulses because high-frequency components fail to advance at $c_{\mathrm{KK}}(\omega) > c_0$.

<img src="figures/fig12_broadband_pulse_and_causality.png" width="700" alt="Broadband 2-cycle pulse waveforms against causal Kramers-Kronig theory and cycle-count operating envelope">

*Figure 12. Broadband pulse and causality audit (`results/broadband_pulse_causality.json`). (a) 2-cycle broadband pulse (`112%` bandwidth) at $x=60\text{ mm}$ comparing exact causal KK propagation against Route A ($y=2$) and Route B (`no_dispersion`). (b) Full-waveform $L_2$ error across $N_{\mathrm{cycles}} \in [1.5, 18]$ for `8 mm` skull thickness vs. `60 mm` bone waveguide.*

### 3. Multi-tissue global scalar `medium.alpha_power` & CT diploë local Hadamard blow-up

In k-Wave, `sound_speed`, `density`, and `alpha_coeff` can be 3-D spatial arrays, **but `medium.alpha_power` ($y$) must be a single global scalar**. In CT-mapped skulls where porous trabecular diploë reaches $5\text{--}10\text{ dB/(cm·MHz)}$ ([Singh et al., 2024](https://doi.org/10.1038/s41598-024-51623-5)), a global compromise near $y \approx 1$ fails in two ways:
1. **Voxel-dependent under-attenuation ($y > 1$):** At global $y = 1.05$, brain parenchyma (`0.58 dB/(cm·MHz)`) loses only $-4.2\%$, cortical bone (`1.87`) loses $-22.0\%$, and porous diploë (`10.0`) loses **$-51.6\%$** with a $+41.7\%$ local phase-speed surge. At global **$y = 2.0$**, all tissues simultaneously stay within **$0.4\%$** of target at $f_0$.
2. **Single-layer CT diploë Hadamard blow-up ($y < 1$):** At $y = 0.95$, a homogeneous cortical skull (`1.87 dB/(cm·MHz)`) is completely stable ($M(k_0) = +0.73 > 0$, $|p|_{\max} = 1.26\times 10^{-3}\text{ Pa}$). Inserting a $2.5\text{ mm}$ porous diploë core (`9.5 dB/(cm·MHz)`, $c_0 = 2500\text{ m/s}$) drives local stiffness negative ($M(k_0) = -0.11$, $M(k_{\min}) = -0.30 < 0$), triggering localized Hadamard blow-up to **$8.79\times 10^{61}\text{ Pa}$**. Switching global $y = 2.0$ (`Route A`) enforces $\eta(\mathbf{r}) \equiv 0$ ($M \equiv 1$) across arbitrarily attenuating CT voxels.

<img src="figures/fig13_multitissue_ct_voxel_stability.png" width="700" alt="Multi-tissue bias under global scalar alpha_power and CT voxel Hadamard stability plane">

*Figure 13. Heterogeneous CT multi-tissue coupling (`results/multitissue_ct_stability.json`). (a) Simultaneous tissue attenuation error across global scalar $y \in [1.02, 2.00]$. (b) Local Hadamard stability boundary $(y, \alpha_{\mathrm{lit}})$ showing why $y=0.95$ survives homogeneous cortical bone yet blows up inside a `2.5 mm` trabecular diploë layer.*

### 4. Cross-backend compatibility (`MATLAB`, `C++ OMP`, `CUDA`, `k-wave-python`)

Because `kspaceFirstOrder_saveToDisk.m` pre-computes `absorb_tau` and `absorb_eta` into HDF5 without propagating MATLAB-only `alpha_mode = 'no_dispersion'` bypasses—and both C++ binaries (`kspaceFirstOrder-OMP` and `kspaceFirstOrder-CUDA`) reject `alpha_power == 1.0`—workflows using **`k-wave-python`** (which executes exclusively through the HDF5 + C++/CUDA binary pipeline) inherit the exact same restriction (`results/backend_ecosystem_matrix.json`):

| Backend / Ecosystem | Exact `y = 1` + `no_dispersion` | Dispersive $y \approx 1$ | `fitPowerLawParams` | **Route A (`y = 2`, $f_0$-matched)** |
|---|---|---|---|---|
| **MATLAB CPU** (`.m` solver) | Supported (−0.49%, no KK phase) | Distorted / blow-up | −30% to −53% 2-D focus | **Safe & exact at $f_0$** |
| **C++ OpenMP** (`kspaceFirstOrder-OMP`) | Rejected (`y == 1` C++ guard) | Distorted / blow-up | −30% to −53% 2-D focus | **Safe & exact at $f_0$** |
| **CUDA GPU** (`kspaceFirstOrder-CUDA`) | Rejected; ignores `no_dispersion` | +56.7% (`1.01`); blow-up (`0.99`) | −30% to −53% 2-D focus | **Safe & exact at $f_0$** |
| **`k-wave-python`** (HDF5 → OMP/CUDA) | Rejected by C++/CUDA binaries | Distorted / blow-up | −30% to −53% 2-D focus | **Universal portable choice** |

## Conclusion

To avoid both algebraic mismatch and the fractional-Laplacian singularity in k-Wave, **use $y=2$ with $\alpha_{\mathrm{coeff}} = \alpha_{\mathrm{lit}} f_0^{1-y}$ (`f0` in MHz)** as a **reference-frequency-matched** configuration whenever phase-speed accuracy and GPU/CUDA portability matter (keeping in mind that attenuation scales quadratically rather than linearly away from $f_0$). Use $y=1$ with `no_dispersion` only on CPU MATLAB paths when linear broadband attenuation is strictly required and Kramers–Kronig phase dispersion is expendable; never rely on $y \approx 1$ under default dispersion or `fitPowerLawParams` without checking phase-speed distortion.

## Reproduction

Dependencies are separated into three tiers so lightweight checks and figure regeneration do not require a MATLAB license:

| Tier | Scope | Requirements | Run in GitHub Actions CI? |
|---|---|---|---|
| **1. Python analytical self-check** | Unit conversion, parameter matching, and analytical PDE checks (`src/simulate_1d.py`; not a k-Wave numerical solver) | Python 3.11+, `requirements.txt` (`numpy`, `matplotlib`) | Yes |
| **2. Python figure plotting** | Regenerate all 17 figures in `figures/` from committed `results/*.json` files | Python 3.11+, `requirements.txt` (`numpy`, `matplotlib`) | Yes |
| **3. MATLAB numerical benchmarks** | Re-run all 1-D & 2-D k-Wave simulations and regenerate `results/*.json` (local MATLAB or free GitHub Actions MATLAB runner) | **MATLAB R2026a + k-Wave 1.4.1** on `PATH` (or `.github/workflows/matlab_cloud_benchmarks.yml`) | Yes (`matlab_cloud_benchmarks.yml`) |

### Tier 1 & 2: Python-Only Analytical Checks & Plotting (No MATLAB Required)

```bash
pip install -r requirements.txt

# Tier 1: analytical parameter-transfer & PDE sanity checks
python src/simulate_1d.py

# Tier 2: regenerate all 17 figures from committed results/*.json
python src/run_experiments.py --plot-only
python src/plot_near_y1_frequency_scan.py
python src/plot_v12_extensions.py

# Optional: re-run Part 4 1-D/2-D heterogeneous & broadband k-space solver in pure Python
python src/run_v12_transcranial_and_broadband.py
```

### Tier 3: Full MATLAB + k-Wave Numerical Benchmarks

With **MATLAB R2026a** and **k-Wave 1.4.1** installed locally (or triggered directly via GitHub Actions `Run Native MATLAB + k-Wave Cloud Benchmarks`):

```bash
python src/run_experiments.py
python src/plot_near_y1_frequency_scan.py
```

Or directly inside MATLAB: `addpath('src/matlab'); run_all_benchmarks; run_transcranial_and_broadband_v12;`. Every JSON file in `results/` is regenerated from committed code:

| File | Produced by |
|---|---|
| `results/results.json`, `results/matlab_results.json`, `results/results_n_sweep.json` | `src/matlab/run_all_benchmarks.m` (`run_kwave_experiments.m`) |
| `results/near_y_frequency_y*.json` | `src/matlab/run_near_y_frequency_scans.m` |
| `results/controls_y098.json` | `src/matlab/run_controls.m` |
| `results/singularity_scan.json`, `results/tan_scaling_check.json`, `results/grid_resolution_check.json` | `src/matlab/run_singularity_and_diagnostics.m` |
| `results/y11_no_dispersion.json`, `results/y1_no_dispersion_fullband.json` | `src/matlab/run_singularity_and_diagnostics.m` |
| `results/worked_example_part3.json`, `results/fit_power_law_params_audit.json` | `src/matlab/run_singularity_and_diagnostics.m` |
| `results/interior_source_validation.json` | `src/matlab/validate_interior_source.m` |
| `results/cuda_y1_backend_control_20260914.json` | `src/matlab/validate_kwave_cuda_y1_*.m` (optional GPU control) |
| `results/transcranial_focusing_2d.json`, `results/broadband_pulse_causality.json`, `results/multitissue_ct_stability.json`, `results/backend_ecosystem_matrix.json` | `src/matlab/run_transcranial_and_broadband_v12.m` & `src/run_v12_transcranial_and_broadband.py` |

## Limitations

- Fluid-acoustic compressional model: while Part 4 benchmarks heterogeneous 2-D curved-skull focusing, Fabry–Pérot slab interference, and 3-layer CT diploë stability, elastic longitudinal-to-shear mode conversion (`pstdElastic2D/3D`) at oblique incidence angles ($>20^\circ$) and explicit microstructural trabecular scattering require full viscoelastic solid modeling.
- Off-$f_0$ quadratic scaling in Route A (`y = 2`): accurate to $<2.5\%$ waveform $L_2$ error down to 3-cycle pulses (`75%` bandwidth) across an `8 mm` skull, but ultra-wideband pulses spanning multiple octaves over long bone paths (`60 mm`) require multi-relaxation or causal time-domain solvers.
- Precompiled binary versions: C++/CUDA HDF5 behavior reflects k-Wave 1.4.1 and `kspaceFirstOrder-OMP/CUDA v1.3`; future upstream releases should be re-checked with the included verification scripts.

## Author

Yue Wang ([Yuewang04](https://github.com/Yuewang04))

## Citation

Machine-readable metadata is provided in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json).

```bibtex
@software{wang2026kwave,
  author       = {Wang, Yue},
  title        = {kwave-power-law-attenuation-calibration: Reproducible numerical and analytical audit of k-Wave power-law attenuation calibration near y=1},
  month        = nov,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.1.0},
  doi          = {10.5281/zenodo.24521031},
  url          = {https://doi.org/10.5281/zenodo.24521031}
}
```

The concept DOI [10.5281/zenodo.23804833](https://doi.org/10.5281/zenodo.23804833) always resolves to the latest version (v1.1.0 archive: [doi:10.5281/zenodo.24521031](https://doi.org/10.5281/zenodo.24521031); v1.0.0 archive: [doi:10.5281/zenodo.23804834](https://doi.org/10.5281/zenodo.23804834)).

## References

- Aubry, J.-F. et al. “Benchmark problems for transcranial ultrasound simulation: Intercomparison of compressional wave models.” *JASA* 152(2), 1003–1019 (2022). DOI: [10.1121/10.0013426](https://doi.org/10.1121/10.0013426)
- Treeby, B. E. & Cox, B. T. “Modeling power law absorption and dispersion for acoustic propagation using the fractional Laplacian.” *JASA* 127(5), 2741–2748 (2010). DOI: [10.1121/1.3377056](https://doi.org/10.1121/1.3377056)
- Treeby, B. E. & Cox, B. T. “Modeling power law absorption and dispersion in viscoelastic solids using a split-field and the fractional Laplacian.” *JASA* 136(4), 1490–1500 (2014). DOI: [10.1121/1.4894790](https://doi.org/10.1121/1.4894790)
- Singh, A., Jiménez-Gambín, S. & Konofagou, E. E. “An all-ultrasound cranial imaging method to establish the relationship between cranial FUS incidence angle and transcranial attenuation in non-human primates in 3D.” *Scientific Reports* 14, 1488 (2024). DOI: [10.1038/s41598-024-51623-5](https://doi.org/10.1038/s41598-024-51623-5)
- Bamber, J. C. “Attenuation and Absorption.” In *Physical Principles of Medical Ultrasonics*, 2nd ed., Ch. 4 (2004). DOI: [10.1002/0470093978.ch4](https://doi.org/10.1002/0470093978.ch4)
- k-Wave documentation, “The k-Wave Manual / power-law absorption and dispersion.” [k-wave.org](https://www.k-wave.org/documentation.php)

## Feedback and license

Questions, corrections, and reproducibility reports are welcome through [GitHub Issues](https://github.com/Yuewang04/kwave-power-law-attenuation-calibration/issues). Licensed under the MIT License; see [LICENSE](LICENSE).
