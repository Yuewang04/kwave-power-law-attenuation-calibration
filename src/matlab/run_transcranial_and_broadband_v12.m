function run_transcranial_and_broadband_v12(results_dir)
%RUN_TRANSCRANIAL_AND_BROADBAND_V12  Run all Part 4 (v1.2.0) benchmarks in native MATLAB + k-Wave
%   and overwrite results/transcranial_focusing_2d.json, results/broadband_pulse_causality.json,
%   and results/multitissue_ct_stability.json in the exact schema consumed by src/run_experiments.py.
%
%   Usage (local server or GitHub Actions matlab-actions/run-command):
%     addpath(genpath('/path/to/k-Wave'));
%     addpath('src/matlab');
%     run_transcranial_and_broadband_v12();

if nargin < 1 || isempty(results_dir)
    here = fileparts(mfilename('fullpath'));
    results_dir = fullfile(fileparts(fileparts(here)), 'results');
end
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

Np2dB = 20 * log10(exp(1));
alpha_lit = 21.5 * Np2dB / 100;   % 1.867466 dB/(cm*MHz)
f0_MHz = 0.5;
f0_Hz  = 0.5e6;
target_dB_cm = alpha_lit * f0_MHz;
c_water = 1500.0; rho_water = 1000.0;
c_bone  = 3100.0; rho_bone  = 2200.0;
prov_str = sprintf('Native MATLAB %s + k-Wave (kspaceFirstOrder1D / kspaceFirstOrder2D)', version);

%% ========================================================================
%  PART 4.1A: 1-D Heterogeneous Water-Skull-Water Slab Sweep (4.0..10.0 mm)
%  ========================================================================
fprintf('[Part 4.1A] Running 1-D kspaceFirstOrder1D water-skull-water slab sweep...\n');
dx1 = 0.25e-3; Nx1 = 512;
kgrid1 = kWaveGrid(Nx1, dx1);
dt1 = 0.18 * dx1 / c_bone;
Nt1 = floor(105e-6 / dt1) + 1;
kgrid1.setTime(Nt1, dt1);
t_vec1 = (0:Nt1-1) * dt1;

src_idx1 = 49;   % 1-based index matching 0-based 48
sens_idx1 = 341;
skull_start1 = 161;

% Pure water reference
med_w = struct('sound_speed', c_water*ones(Nx1,1), 'density', rho_water*ones(Nx1,1), 'sound_speed_ref', c_bone);
src1 = struct('p_mask', zeros(Nx1,1), 'p', toneBurst(1/dt1, f0_Hz, 18));
src1.p_mask(src_idx1) = 1;
sen1 = struct('mask', zeros(Nx1,1), 'record', {{'p'}});
sen1.mask(sens_idx1) = 1;
res_w = kspaceFirstOrder1D(kgrid1, med_w, src1, sen1, 'PMLSize', 24, 'PMLInside', true, 'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);
phasor_w = sum(res_w.p(1,:) .* exp(-1i * 2*pi*f0_Hz * t_vec1)) * dt1;

d_list = 4.0:0.5:10.0;
slab_cfgs = {
    'y1_no_disp',        1.0000, alpha_lit,                     'no_dispersion';
    'routeA_y2_matched', 2.0000, alpha_lit * f0_MHz^(1 - 2.0),  'default';
    'disp_y1p01',        1.0100, alpha_lit * f0_MHz^(1 - 1.01), 'default';
    'fit_ydes_1p00',     1.0178, 8.0416,                        'default';
    'fit_ydes_1p01',     1.0237, 4.4853,                        'default'
};

alpha_b_np_m = target_dB_cm * 100.0 / Np2dB;
w0 = 2 * pi * f0_Hz;
kw = w0 / c_water;
kb = (w0 / c_bone) - 1i * alpha_b_np_m;
Zw = rho_water * c_water;
Zb = rho_bone * w0 / kb;

slab_rows = repmat(struct('thickness_mm', 0, 'exact_T_abs', 0, 'exact_phase_deg', 0, 'models', struct()), numel(d_list), 1);
for id = 1:numel(d_list)
    d_mm = d_list(id);
    d_m  = d_mm * 1e-3;
    ncells = round(d_m / dx1);
    denom_ex = cos(kb * d_m) + 0.5i * (Zb/Zw + Zw/Zb) * sin(kb * d_m);
    T_exact = (1.0 / denom_ex) * exp(1i * kw * d_m);

    models_s = struct();
    for ic = 1:size(slab_cfgs, 1)
        mkey = slab_cfgs{ic,1}; yv = slab_cfgs{ic,2}; ac = slab_cfgs{ic,3}; md = slab_cfgs{ic,4};
        med = struct();
        med.sound_speed = c_water * ones(Nx1, 1);
        med.density     = rho_water * ones(Nx1, 1);
        med.alpha_coeff = zeros(Nx1, 1);
        idx_sk = skull_start1:(skull_start1 + ncells - 1);
        med.sound_speed(idx_sk) = c_bone;
        med.density(idx_sk)     = rho_bone;
        med.alpha_coeff(idx_sk) = ac;
        med.alpha_power = yv;
        med.sound_speed_ref = c_bone;
        if strcmp(md, 'no_dispersion'), med.alpha_mode = 'no_dispersion'; end

        rs = kspaceFirstOrder1D(kgrid1, med, src1, sen1, 'PMLSize', 24, 'PMLInside', true, 'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);
        ps = sum(rs.p(1,:) .* exp(-1i * 2*pi*f0_Hz * t_vec1)) * dt1;
        T_num = ps / phasor_w;
        models_s.(mkey) = struct( ...
            'T_abs', abs(T_num), ...
            'amp_err_pct', 100.0 * (abs(T_num) - abs(T_exact)) / abs(T_exact), ...
            'phase_err_deg', rad2deg(angle(T_num / T_exact)) ...
        );
    end
    slab_rows(id).thickness_mm = d_mm;
    slab_rows(id).exact_T_abs = abs(T_exact);
    slab_rows(id).exact_phase_deg = rad2deg(angle(T_exact));
    slab_rows(id).models = models_s;
end

%% ========================================================================
%  PART 4.1B: 2-D Heterogeneous Focused Transcranial Beam (kspaceFirstOrder2D)
%  ========================================================================
fprintf('[Part 4.1B] Running 2-D kspaceFirstOrder2D focused transcranial suite...\n');
Nz = 272; Nx = 256; dx2 = 0.40e-3;
kgrid2 = kWaveGrid(Nz, dx2, Nx, dx2);
z_mm = (0:Nz-1) * dx2 * 1e3;
x_mm = ((0:Nx-1) - floor(Nx/2)) * dx2 * 1e3;
[ZZ, XX] = ndgrid(z_mm, x_mm);
skull_mask = (hypot(ZZ - 96.0, XX) <= 72.0) & (hypot(ZZ - 96.0, XX) >= 65.5) & (ZZ <= 62.0);

% Exact focused curved transducer mask (ROC = 64.0 mm, aperture = 56.0 mm, focus at z = 75.2 mm)
ix0 = floor(Nx/2) + 1;
src_arc = zeros(Nz, Nx);
for ix = 1:Nx
    xv = x_mm(ix);
    if abs(xv) <= 28.0
        zv = 75.2 - sqrt(64.0^2 - xv^2);
        iz = round(zv / (dx2 * 1e3)) + 1;
        src_arc(iz, ix) = 1;
    end
end
[src_iz, src_ix] = find(src_arc > 0);

dt2 = 0.20 * dx2 / c_bone;
Nt2 = floor(92e-6 / dt2) + 1;
kgrid2.setTime(Nt2, dt2);
t_all2 = (0:Nt2-1) * dt2;
ph_idx = (t_all2 >= 62e-6) & (t_all2 < 82e-6);

% Precompute sub-grid phase-aligned 18-cycle source matrix [num_src_pts x Nt2]
z_src_col = reshape(z_mm(src_iz), [], 1);
x_src_col = reshape(x_mm(src_ix), [], 1);
exact_dist = hypot(z_src_col - 75.2, x_src_col) * 1e-3;
t_delay = (exact_dist - 64.0e-3) / c_water;
burst_dur = 18.0 / f0_Hz;
t_rel = t_all2 - t_delay - 1.5e-6;
win2 = zeros(size(t_rel));
in_b = (t_rel >= 0) & (t_rel <= burst_dur);
win2(in_b) = exp(-0.5 * (((t_rel(in_b) - 0.5*burst_dur) / (burst_dur/6.0)).^2));
src2_p_mat = win2 .* sin(2*pi*f0_Hz * t_rel);

cases2d = {
    'water_free',         2.0000, 0.0,                            'default',       false;
    'ref_y1_nodisp',      1.0000, alpha_lit,                      'no_dispersion', true;
    'routeA_y2_matched',  2.0000, alpha_lit * f0_MHz^(1 - 2.0),   'default',       true;
    'disp_y1p01',         1.0100, alpha_lit * f0_MHz^(1 - 1.01),  'default',       true;
    'fit_ydes_1p01',      1.0237, 4.4853,                         'default',       true;
    'fit_ydes_1p00',      1.0178, 8.0416,                         'default',       true
};

env_map = struct();
ax_ph_map = struct();
for ic = 1:size(cases2d, 1)
    tag = cases2d{ic,1}; yv = cases2d{ic,2}; ac = cases2d{ic,3}; md = cases2d{ic,4}; has_sk = cases2d{ic,5};
    med2 = struct();
    med2.sound_speed = c_water * ones(Nz, Nx);
    med2.density     = rho_water * ones(Nz, Nx);
    if has_sk
        med2.sound_speed(skull_mask) = c_bone;
        med2.density(skull_mask)     = rho_bone;
        med2.alpha_coeff = zeros(Nz, Nx);
        med2.alpha_coeff(skull_mask) = ac;
        med2.alpha_power = yv;
        if strcmp(md, 'no_dispersion'), med2.alpha_mode = 'no_dispersion'; end
    end
    src2 = struct('p_mask', src_arc, 'p', src2_p_mat);
    med2.sound_speed_ref = c_bone;
    sen2 = struct('mask', zeros(Nz, Nx), 'record', {{'p', 'p_max_all'}});
    sen2.mask(:, ix0) = 1;
    r2 = kspaceFirstOrder2D(kgrid2, med2, src2, sen2, 'PMLSize', 16, 'PMLInside', true, ...
        'PlotSim', false, 'PlotLayout', false, 'PlotPML', false, 'DataCast', 'double');
    env_map.(tag) = reshape(r2.p_max_all, [Nz, Nx]);
    ax_ph_map.(tag) = sum(r2.p(:, ph_idx) .* exp(-1i * 2*pi*f0_Hz * t_all2(ph_idx)), 2);
    fprintf('  Finished 2-D %s\n', tag);
end

post_iz = find((z_mm >= 42.0) & (z_mm <= 98.0));
[~, rel_pk] = max(env_map.ref_y1_nodisp(post_iz, ix0));
iz_ref_pk = post_iz(rel_pk);
scale_mpa = 1.0 / env_map.ref_y1_nodisp(iz_ref_pk, ix0);
[z_ref_foc, p_ref_foc] = local_subgrid_peak(z_mm(post_iz), env_map.ref_y1_nodisp(post_iz, ix0).' * scale_mpa);
ph_ref_target = ax_ph_map.ref_y1_nodisp(iz_ref_pk);

cases_out = struct();
for ic = 1:size(cases2d, 1)
    tag = cases2d{ic,1};
    em = env_map.(tag) * scale_mpa;
    [zf, pf] = local_subgrid_peak(z_mm(post_iz), em(post_iz, ix0).');
    pt = em(iz_ref_pk, ix0);
    dphi = rad2deg(angle(ax_ph_map.(tag)(iz_ref_pk) / ph_ref_target));
    cases_out.(tag) = struct( ...
        'z_focus_mm', round(zf, 3), ...
        'focal_shift_mm', round(zf - z_ref_foc, 3), ...
        'peak_focal_mpa', round(pf, 4), ...
        'peak_err_vs_ref_pct', round(100*(pf - p_ref_foc)/p_ref_foc, 2), ...
        'pressure_at_target_mpa', round(pt, 4), ...
        'target_err_vs_ref_pct', round(100*(pt - p_ref_foc)/p_ref_foc, 2), ...
        'phase_err_at_target_deg', round(dphi, 2), ...
        'axial_profile_mpa', round(em(:, ix0).', 5), ...
        'lateral_profile_at_ref_focus_mpa', round(em(iz_ref_pk, :), 5) ...
    );
end

iz_c = find((z_mm >= 8.0) & (z_mm <= 100.0));
ix_c = find((x_mm >= -42.0) & (x_mm <= 42.0));
fields_2d = struct();
for fn = {'ref_y1_nodisp', 'routeA_y2_matched', 'disp_y1p01', 'fit_ydes_1p00'}
    k = fn{1};
    fields_2d.(k) = round(env_map.(k)(iz_c, ix_c) * scale_mpa, 4);
end

foc_json = struct( ...
    'solver_provenance', prov_str, ...
    'slab_1d_sweep', slab_rows, ...
    'focusing_2d', struct( ...
        'grid', struct('Nz', Nz, 'Nx', Nx, 'dx_mm', 0.40, 'f0_MHz', 0.5, 'ROC_mm', 64.0, 'aperture_mm', 56.0, 'skull_thickness_mm', 6.5), ...
        'z_mm', round(z_mm, 3), ...
        'x_mm', round(x_mm, 3), ...
        'z_crop_mm', round(z_mm(iz_c), 3), ...
        'x_crop_mm', round(x_mm(ix_c), 3), ...
        'skull_mask_crop', double(skull_mask(iz_c, ix_c)), ...
        'transducer_z_mm', round(z_src_col.', 3), ...
        'transducer_x_mm', round(x_src_col.', 3), ...
        'cases', cases_out, ...
        'fields_2d_mpa', fields_2d ...
    ) ...
);
local_write_json(fullfile(results_dir, 'transcranial_focusing_2d.json'), foc_json);

%% ========================================================================
%  PART 4.2: Broadband Short-Pulse & Kramers-Kronig Causality (1.5..18 cyc)
%  ========================================================================
fprintf('[Part 4.2] Running broadband short-pulse Kramers-Kronig suite...\n');
dx_b = 0.25e-3; Nx_b = 720;
kgrid_b = kWaveGrid(Nx_b, dx_b);
dt_b = 0.15 * dx_b / c_bone;
Nt_b = floor(68e-6 / dt_b) + 1;
kgrid_b.setTime(Nt_b, dt_b);
src_b = 49;
sens_8 = src_b + round(8.0e-3 / dx_b);
sens_60 = src_b + round(60.0e-3 / dx_b);

cyc_list = [1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0];
cyc_rows = repmat(struct('num_cycles', 0, 'frac_bw_minus6db_pct', 0, 'skull_8mm', struct(), 'waveguide_60mm', struct()), numel(cyc_list), 1);
wf_2cyc = struct();

a0_kk = 100.0 * alpha_lit * (1e-6 / (2*pi)) / Np2dB;

for ic = 1:numel(cyc_list)
    nc = cyc_list(ic);
    tb_sig = local_frac_toneburst(dt_b, f0_Hz, nc);
    bw_pct = local_bw_minus6db(dt_b, tb_sig, f0_Hz);

    src_st = struct('p_mask', zeros(Nx_b,1), 'p', tb_sig);
    src_st.p_mask(src_b) = 1;
    sen_st = struct('mask', zeros(Nx_b,1), 'record', {{'p'}});
    sen_st.mask([sens_8, sens_60]) = 1;

    % Lossless bone trace -> exact KK causal propagation
    med_0 = struct('sound_speed', c_bone*ones(Nx_b,1), 'density', rho_bone*ones(Nx_b,1));
    r_0 = kspaceFirstOrder1D(kgrid_b, med_0, src_st, sen_st, 'PMLSize', 24, 'PMLInside', true, 'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);
    kk_8  = local_apply_kk(r_0.p(1,:).', dt_b, 8.0e-3, f0_Hz, a0_kk);
    kk_60 = local_apply_kk(r_0.p(2,:).', dt_b, 60.0e-3, f0_Hz, a0_kk);

    % Route A (y=2 matched), Route B (y=1 no_dispersion), & Route D (fit y_des=1.01)
    med_y2 = struct('sound_speed', c_bone*ones(Nx_b,1), 'density', rho_bone*ones(Nx_b,1), ...
                    'alpha_coeff', (alpha_lit * f0_MHz^(-1))*ones(Nx_b,1), 'alpha_power', 2.0);
    r_y2 = kspaceFirstOrder1D(kgrid_b, med_y2, src_st, sen_st, 'PMLSize', 24, 'PMLInside', true, 'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);

    med_y1 = struct('sound_speed', c_bone*ones(Nx_b,1), 'density', rho_bone*ones(Nx_b,1), ...
                    'alpha_coeff', alpha_lit*ones(Nx_b,1), 'alpha_power', 1.0, 'alpha_mode', 'no_dispersion');
    r_y1 = kspaceFirstOrder1D(kgrid_b, med_y1, src_st, sen_st, 'PMLSize', 24, 'PMLInside', true, 'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);

    med_ft = struct('sound_speed', c_bone*ones(Nx_b,1), 'density', rho_bone*ones(Nx_b,1), ...
                    'alpha_coeff', 4.4853*ones(Nx_b,1), 'alpha_power', 1.0237);
    r_ft = kspaceFirstOrder1D(kgrid_b, med_ft, src_st, sen_st, 'PMLSize', 24, 'PMLInside', true, 'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);

    cyc_rows(ic).num_cycles = nc;
    cyc_rows(ic).frac_bw_minus6db_pct = round(bw_pct, 1);
    cyc_rows(ic).skull_8mm = struct( ...
        'routeA_y2', local_pulse_metrics(r_y2.p(1,:).', kk_8, dt_b), ...
        'routeB_y1_nodisp', local_pulse_metrics(r_y1.p(1,:).', kk_8, dt_b), ...
        'routeD_fit_1p01', local_pulse_metrics(r_ft.p(1,:).', kk_8, dt_b) ...
    );
    cyc_rows(ic).waveguide_60mm = struct( ...
        'routeA_y2', local_pulse_metrics(r_y2.p(2,:).', kk_60, dt_b), ...
        'routeB_y1_nodisp', local_pulse_metrics(r_y1.p(2,:).', kk_60, dt_b), ...
        'routeD_fit_1p01', local_pulse_metrics(r_ft.p(2,:).', kk_60, dt_b) ...
    );

    if abs(nc - 2.0) < 1e-6
        t_us = ((0:Nt_b-1) * dt_b * 1e6).';
        wm = (t_us >= 15.0) & (t_us <= 29.0);
        pk_norm = max(abs(kk_60));
        nfft_s = 16384;
        fr_mhz = ((0:(nfft_s/2)) / (nfft_s * dt_b)) / 1e6;
        fm = (fr_mhz >= 0.05) & (fr_mhz <= 1.35);
        sp_kk_all = abs(fft(kk_60, nfft_s)); sp_kk = sp_kk_all(1:nfft_s/2+1).';
        sp_y2_all = abs(fft(r_y2.p(2,:).', nfft_s)); sp_y2 = sp_y2_all(1:nfft_s/2+1).';
        sp_y1_all = abs(fft(r_y1.p(2,:).', nfft_s)); sp_y1 = sp_y1_all(1:nfft_s/2+1).';
        sp_norm = max(sp_kk);
        wf_2cyc = struct( ...
            'distance_mm', 60.0, ...
            'causal_arrival_t0_us', round(60.0e-3 / c_bone * 1e6, 3), ...
            't_us', round(t_us(wm).', 4), ...
            'exact_kk_norm', round((kk_60(wm) / pk_norm).', 5), ...
            'routeA_y2_norm', round((r_y2.p(2,wm) / pk_norm), 5), ...
            'routeB_nodisp_norm', round((r_y1.p(2,wm) / pk_norm), 5), ...
            'freq_MHz', round(fr_mhz(fm), 4), ...
            'spec_kk_norm', round(sp_kk(fm) / sp_norm, 5), ...
            'spec_y2_norm', round(sp_y2(fm) / sp_norm, 5), ...
            'spec_nodisp_norm', round(sp_y1(fm) / sp_norm, 5) ...
        );
    end
end
local_write_json(fullfile(results_dir, 'broadband_pulse_causality.json'), struct( ...
    'solver_provenance', prov_str, 'cycle_sweep', cyc_rows, 'waveform_2cyc_60mm', wf_2cyc));

%% ========================================================================
%  PART 4.3: Multi-Tissue Scalar alpha_power & 3-Layer CT Diploe Stability
%  ========================================================================
fprintf('[Part 4.3] Running multi-tissue & CT diploe stability suite...\n');
t_defs = {
    'Brain',     1545.0, 0.58;
    'Cortical',  3100.0, alpha_lit;
    'Diploe_5',  2500.0, 5.00;
    'Diploe_10', 2200.0, 10.00
};
yg_list = [1.02, 1.05, 1.10, 1.20, 1.50, 2.00];
tm_rows = repmat(struct('global_y', 0, 'tissues', struct()), numel(yg_list), 1);
for iy = 1:numel(yg_list)
    yv = yg_list(iy);
    ts = struct();
    for it = 1:size(t_defs, 1)
        tk = t_defs{it,1}; c_t = t_defs{it,2}; al_t = t_defs{it,3};
        cf = al_t * f0_MHz^(1 - yv);
        [act_db, cp_ms] = local_self_consistent_pde(f0_MHz, cf, yv, c_t, Np2dB);
        t_tgt = al_t * f0_MHz;
        ts.(tk) = struct( ...
            'alpha_coeff', round(cf, 4), ...
            'target_db_cm', round(t_tgt, 4), ...
            'actual_db_cm', round(act_db, 4), ...
            'att_err_pct', round(100*(act_db - t_tgt)/t_tgt, 2), ...
            'cp_ms', round(cp_ms, 1), ...
            'cp_shift_pct', round(100*(cp_ms - c_t)/c_t, 2) ...
        );
    end
    tm_rows(iy).global_y = yv;
    tm_rows(iy).tissues = ts;
end

ct_specs = {
    'Homogeneous cortical skull (y = 0.95)',            0.95, alpha_lit;
    'CT 3-layer skull w/ diploe 6.0 (y = 0.95)',        0.95, 6.0;
    'CT 3-layer skull w/ diploe 9.5 (y = 0.95)',        0.95, 9.5;
    'CT 3-layer skull w/ diploe 9.5 (Route A: y = 2.0)', 2.00, 9.5
};
kgrid_c = kWaveGrid(512, 0.25e-3);
kgrid_c.setTime(floor(95e-6 / (0.15*0.25e-3/c_bone)) + 1, 0.15*0.25e-3/c_bone);
ct_rows = repmat(struct('label', '', 'y', 0, 'alpha_diploe_lit', 0, 'diverged', false, ...
    'max_abs_pressure_pa', 0, 'core_M_at_k0', 0, 'core_M_at_kmin', 0), size(ct_specs,1), 1);
for ir = 1:size(ct_specs, 1)
    lbl = ct_specs{ir,1}; yv = ct_specs{ir,2}; acore = ct_specs{ir,3};
    med_c = struct('sound_speed', c_water*ones(512,1), 'density', rho_water*ones(512,1), 'alpha_coeff', zeros(512,1));
    med_c.sound_speed(151:158) = c_bone; med_c.density(151:158) = rho_bone; med_c.alpha_coeff(151:158) = alpha_lit * f0_MHz^(1-yv);
    cc = 2500.0; rc = 1800.0; if acore < 2.0, cc = c_bone; rc = rho_bone; end
    med_c.sound_speed(159:168) = cc;     med_c.density(159:168) = rc;       med_c.alpha_coeff(159:168) = acore * f0_MHz^(1-yv);
    med_c.sound_speed(169:176) = c_bone; med_c.density(169:176) = rho_bone; med_c.alpha_coeff(169:176) = alpha_lit * f0_MHz^(1-yv);
    med_c.sound_speed(177:end) = 1545.0; med_c.density(177:end) = 1040.0;   med_c.alpha_coeff(177:end) = 0.58 * f0_MHz^(1-yv);
    med_c.alpha_power = yv;
    src_c = struct('p_mask', zeros(512,1), 'p', toneBurst(1/kgrid_c.dt, f0_Hz, 18)); src_c.p_mask(49) = 1;
    sen_c = struct('mask', ones(512,1), 'record', {{'p_max_all', 'p_min_all', 'p_final'}});
    rc_out = kspaceFirstOrder1D(kgrid_c, med_c, src_c, sen_c, 'PMLSize', 24, 'PMLInside', true, ...
        'PlotSim', false, 'PlotLayout', false, 'PlotPML', false);
    mp = max(max(abs(rc_out.p_max_all(:))), max(abs(rc_out.p_min_all(:))));
    has_nan_inf = any(~isfinite(rc_out.p_final(:))) || any(~isfinite(rc_out.p_max_all(:))) || any(~isfinite(rc_out.p_min_all(:)));
    is_div = has_nan_inf || (~isfinite(mp)) || (mp > 1e6);
    if has_nan_inf || ~isfinite(mp) || mp > 1e290, mp = 1e301; end

    k0_core = 2*pi*f0_Hz / cc;
    kmin_core = 2*pi / (512 * 0.25e-3);
    a0_core = 100.0 * (acore * f0_MHz^(1 - yv)) * ((1e-6/(2*pi))^yv) / Np2dB;
    eta_core = 0.0;
    if abs(yv - 2.0) > 1e-12
        eta_core = 2.0 * a0_core * (cc^yv) * tan(pi*yv/2);
    end
    ct_rows(ir).label = lbl;
    ct_rows(ir).y = yv;
    ct_rows(ir).alpha_diploe_lit = acore;
    ct_rows(ir).diverged = is_div;
    ct_rows(ir).max_abs_pressure_pa = mp;
    ct_rows(ir).core_M_at_k0 = round(1.0 - eta_core * (k0_core^(yv - 1.0)), 4);
    ct_rows(ir).core_M_at_kmin = round(1.0 - eta_core * (kmin_core^(yv - 1.0)), 4);
end

y_cv = linspace(0.84, 0.996, 160);
k0_d = 2*pi*f0_Hz / 2500.0;
kmin_d = 2*pi / (512 * 0.25e-3);
ck0 = zeros(size(y_cv)); ckmin = zeros(size(y_cv));
for ii = 1:numel(y_cv)
    yy = y_cv(ii);
    a0_u = 100.0 * (f0_MHz^(1-yy)) * ((1e-6/(2*pi))^yy) / Np2dB;
    u_eta = 2.0 * a0_u * (2500.0^yy) * tan(pi*yy/2);
    ck0(ii)   = round(1.0 / (u_eta * k0_d^(yy - 1)), 4);
    ckmin(ii) = round(1.0 / (u_eta * kmin_d^(yy - 1)), 4);
end

local_write_json(fullfile(results_dir, 'multitissue_ct_stability.json'), struct( ...
    'solver_provenance', prov_str, ...
    'tissue_matrix', tm_rows, ...
    'ct_sandwich_runs', ct_rows, ...
    'stability_boundary_c2500', struct('y', round(y_cv, 5), 'alpha_crit_k0_db_cm_mhz', ck0, 'alpha_crit_kmin_db_cm_mhz', ckmin) ...
));
fprintf('[v1.2.0 MATLAB] ALL PART-4 JSON BENCHMARKS GENERATED SUCCESSFULLY!\n');
end

%% Helper functions
function [z_pk, val_pk] = local_subgrid_peak(z_arr, prof)
    [~, k] = max(prof);
    if k > 1 && k < numel(prof)
        y0 = prof(k-1); y1 = prof(k); y2 = prof(k+1);
        den = 2*(y0 - 2*y1 + y2);
        del = 0; if abs(den) > 1e-15, del = (y0 - y2)/den; end
        z_pk = z_arr(k) + del * (z_arr(2) - z_arr(1));
        val_pk = y1 - 0.25 * (y0 - y2) * del;
    else
        z_pk = z_arr(k); val_pk = prof(k);
    end
end

function sig = local_frac_toneburst(dt, f0_hz, num_cycles)
    t = 0:dt:(num_cycles/f0_hz + 0.5*dt);
    half = (numel(t) - 1) / 2.0;
    sig_w = max(half / 3.0, 1.0);
    win = exp(-0.5 * (((0:numel(t)-1) - half) / sig_w).^2);
    sig = win .* sin(2*pi*f0_hz * t);
end

function bw_pct = local_bw_minus6db(dt, sig, f0_hz)
    nfft = 32768;
    sp = abs(fft(sig, nfft));
    sp = sp(1:nfft/2+1);
    fr = (0:nfft/2) / (nfft * dt);
    idx = find(sp >= 0.5 * max(sp));
    bw_pct = 100.0 * (fr(idx(end)) - fr(idx(1))) / f0_hz;
end

function out = local_apply_kk(trace_col, dt, dist_m, f0_hz, a0)
    N_pad = 32768;
    S = fft(trace_col, N_pad);
    freqs = [0:(N_pad/2), -(N_pad/2-1):-1].' / (N_pad * dt);
    w = 2*pi*abs(freqs);
    w0 = 2*pi*f0_hz;
    H = ones(N_pad, 1);
    nz = w > 0;
    sgn = sign(freqs(nz));
    H(nz) = exp(-a0 * w(nz) * dist_m - 1i * sgn .* w(nz) .* ((2*a0/pi)*log(w(nz)/w0)) * dist_m);
    full_out = real(ifft(S .* H));
    out = full_out(1:numel(trace_col));
end

function m = local_pulse_metrics(cand, ref_kk, dt)
    pk_r = max(abs(ref_kk));
    pk_c = max(abs(cand));
    idx_on = find(abs(ref_kk) > 0.008 * pk_r, 1, 'first');
    if isempty(idx_on), idx_on = 1; end
    pre_pct = 100.0 * max(abs(cand(1:max(1, idx_on - 5)))) / pk_r;
    sp = abs(fft(cand, 16384));
    sp = sp(1:8193);
    fr = ((0:8192).' / (16384 * dt)) / 1e6;
    bd = (fr >= 0.05) & (fr <= 2.0);
    fc = sum(fr(bd) .* (sp(bd).^2)) / sum(sp(bd).^2);
    m = struct( ...
        'peak_err_pct', round(100*(pk_c - pk_r)/pk_r, 2), ...
        'waveform_l2_err_pct', round(100 * norm(cand - ref_kk) / norm(ref_kk), 2), ...
        'precursor_pct', round(pre_pct, 2), ...
        'centroid_MHz', round(fc, 4) ...
    );
end

function [att_db_cm, cp_ms] = local_self_consistent_pde(f_mhz, alpha_coeff, y, c0, Np2dB)
    w = 2*pi*f_mhz*1e6;
    k = w / c0;
    a0 = 100.0 * alpha_coeff * ((1e-6/(2*pi))^y) / Np2dB;
    tau = -2.0 * a0 * c0^(y - 1);
    eta = 0.0; if abs(y - 2.0) > 1e-12 && abs(y - 1.0) > 1e-12, eta = 2.0 * a0 * c0^y * tan(pi*y/2); end
    for it = 1:60
        km = abs(k);
        bracket = 1.0 - eta * km^(y - 1) - 1i * w * tau * km^(y - 2);
        k = (w / c0) / sqrt(bracket);
    end
    att_db_cm = -imag(k) * Np2dB / 100.0;
    cp_ms = w / real(k);
end

function local_write_json(fpath, s)
    fid = fopen(fpath, 'w');
    fwrite(fid, jsonencode(s, 'PrettyPrint', true), 'char');
    fclose(fid);
end
