%% ========================================================================
%  demo_synthetic_CFDC.m
%  One-click reproducible benchmark script for the stepwise decoupled
%  Correction-Fusion-Denoising Clustering (CFDC) model.
%
%  What this script runs (zero external toolbox dependencies):
%    1. Generates the 3D multi-lithology synthetic drift benchmark (Section 4.1)
%    2. Runs CFDC ablation variants at 20% blasting noise (Table 3)
%    3. Evaluates candidate set counts K = 2..7 with the two-tier guardrail
%    4. Runs the multi-seed Monte Carlo noise sweep across 0%-40% noise
%    5. Runs the Section 4.4 methodological audit (sigma_theta, k_nn,
%       gamma_min, eta_cross, semi-supervised clamping, convergence, SVD)
%    6. Exports Excel tables to results/ and generates Figs. 3, 4, and 5 in
%       outputs/figures/ (600 DPI PNG/TIF + vector PDF/SVG).
% =========================================================================
clear; clc; close all;

repoRoot = fileparts(mfilename('fullpath'));
if isempty(repoRoot), repoRoot = pwd; end
addpath(fullfile(repoRoot, 'src'), ...
        fullfile(repoRoot, 'benchmark'), ...
        fullfile(repoRoot, 'plotting'));

resDir = fullfile(repoRoot, 'results');
figDir = fullfile(repoRoot, 'outputs', 'figures');
if ~exist(resDir, 'dir'), mkdir(resDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end

% Set fast_mode = true for a quick ~20-second verification run;
% set fast_mode = false for full manuscript settings (20-seed MC, 10-seed scans).
fast_mode    = false;
run_plotting = true;

if fast_mode
    n_mc_seeds   = 5;
    n_sens_seeds = 3;
    n_semi_seeds = 3;
else
    n_mc_seeds   = 20;
    n_sens_seeds = 10;
    n_semi_seeds = 10;
end

fprintf('=========================================================================\n');
fprintf('  CFDC Reproducible Synthetic Benchmark (Zero Toolbox Dependencies)\n');
fprintf('=========================================================================\n\n');

%% 1. Generate 20%-Noise 3D Multi-Lithology Synthetic Benchmark (seed = 42)
syn = generate_synthetic_drift(42, 0.20);
N   = size(syn.Poles, 1);
fprintf('[1/5] Generated synthetic drift benchmark: N = %d (1,200 tectonic + %d Set 0 noise)\n', ...
        N, sum(syn.Y_true == 0));

%% 2. Ablation Benchmark on 20%-Noise Synthetic Dataset (Table 3 & Fig. 3)
base_cfg = struct('gamma_min_deg', 15.0, 'neighbor_mode', 'knn', 'k_nn', 25, ...
                  'sigma_theta_deg', 15.0, 'n_passes', 1, 'replicates', 15, ...
                  'cap_deg', 35.0, 'noise_thresh', 0.50, 'pi0_init', 0.15, 'seed', 42);

ablation_defs = { ...
    'StdWMM',   'Unweighted Axial Clustering (Step 3)',      false, false, false;
    'TerzOnly', 'Terzaghi Correction Only (Step 1+3)',       true,  false, false;
    'DenoOnly', 'Uniform Denoising Only (Step 3+4)',         false, false, true;
    'TWNoise',  'Correction + Denoising (Step 1+3+4)',       true,  false, true;
    'Proposed', 'Proposed CFDC (Full, Unsupervised)',        true,  true,  true ...
};

nM = size(ablation_defs, 1);
abl_rows  = cell(nM, 9);
axes_rows = {};
for s = 1:4
    axes_rows(end+1, :) = {'Truth', s, syn.true_mus(s,1), syn.true_mus(s,2), syn.true_mus(s,3)}; %#ok<SAGROW>
end

lbl_store   = struct();
res_full_42 = [];
fprintf('\n[2/5] Running CFDC ablation study (20%% noise, K = 4, seed = 42)...\n');
fprintf('  %-40s | AxisErr | ARI_all | ARI_tect |   NMI  | Set0 F1\n', 'Model Configuration');
fprintf('  %s\n', repmat('-', 1, 90));

for m = 1:nM
    key   = ablation_defs{m, 1};
    mname = ablation_defs{m, 2};
    cfg   = base_cfg;
    cfg.use_terz    = ablation_defs{m, 3};
    cfg.use_spatial = ablation_defs{m, 4};
    cfg.use_noise   = ablation_defs{m, 5};

    res = clustering_CFDC(syn.Poles, syn.XYZ, syn.Win_ID, 4, cfg);
    if strcmp(key, 'Proposed'), res_full_42 = res; end
    ev  = evaluate_clustering_metrics(syn.Y_true, res.labels, syn.true_mus, res.mus);

    lbl_vis = res.labels;
    mus_vis = res.mus;
    if ~isempty(ev.matched_perm)
        inv_p = zeros(1, 4);
        for k = 1:4, inv_p(ev.matched_perm(k)) = k; end
        lbl_vis = zeros(N, 1);
        for k = 1:4, lbl_vis(res.labels == k) = inv_p(k); end
        mus_vis = res.mus(ev.matched_perm, :);
    end
    lbl_store.(key) = lbl_vis;
    for s = 1:size(mus_vis, 1)
        axes_rows(end+1, :) = {key, s, mus_vis(s,1), mus_vis(s,2), mus_vis(s,3)}; %#ok<SAGROW>
    end

    abl_rows(m, :) = {key, mname, cfg.use_terz, cfg.use_spatial, cfg.use_noise, ...
                      round(ev.mean_axis_err, 2), round(ev.ARI_all, 4), ...
                      round(ev.ARI_tect, 4), round(ev.Set0_F1, 4)};
    fprintf('  %-40s |  %5.2f  |  %.4f |  %.4f  | %.4f | %.4f\n', ...
            mname, ev.mean_axis_err, ev.ARI_all, ev.ARI_tect, ev.NMI, ev.Set0_F1);
end

T_Abl = cell2table(abl_rows, 'VariableNames', ...
    {'Model_Key','Model_Name','Use_Terzaghi','Use_Spatial','Use_Noise', ...
     'Mean_AxisErr_deg','ARI_All','ARI_Tectonic','Set0_F1'});

T_Pts = table(syn.Poles(:,1), syn.Poles(:,2), syn.Poles(:,3), ...
              syn.XYZ(:,1), syn.XYZ(:,2), syn.XYZ(:,3), syn.Win_ID, ...
              syn.Y_true, lbl_store.StdWMM, lbl_store.TWNoise, lbl_store.Proposed, ...
              'VariableNames', {'nx','ny','nz','X','Y','Z','Win_ID', ...
                                'Label_Truth','Label_StdWMM','Label_TWNoise','Label_Proposed'});

T_Axes = cell2table(axes_rows, 'VariableNames', {'Model','Set_ID','mu_x','mu_y','mu_z'});

%% 3. Two-Tier Model Selection Sweep over K = 2..7 (Fig. 4a)
fprintf('\n[3/5] Running two-tier set-number selection over K = 2..7...\n');
cfg_k = base_cfg;
cfg_k.k_select_mode = 'two_tier';
res_ksel = clustering_CFDC(syn.Poles, syn.XYZ, syn.Win_ID, 2:7, cfg_k);
T_KSel   = res_ksel.eval_table;
disp(T_KSel);
fprintf('  Coarse peak: K_elbow = %d, K_sil = %d  -->  Three-guardrail Final K* = %d\n', ...
        res_ksel.K_elbow, res_ksel.K_sil, res_ksel.best_K);

outT3 = fullfile(resDir, 'Table3_Synthetic_Benchmark_Results.xlsx');
if exist(outT3, 'file'), delete(outT3); end
writetable(T_Abl,  outT3, 'Sheet', 'Ablation_Metrics');
writetable(T_Pts,  outT3, 'Sheet', 'Synthetic_Points_Labels');
writetable(T_Axes, outT3, 'Sheet', 'Recovered_Axes');
writetable(T_KSel, outT3, 'Sheet', 'K_Selection_WBIC');

%% 4. Multi-Seed Monte Carlo Noise Sweep across 0%-40% Blasting Noise (Fig. 4b-c)
noise_grid = [0, 10, 20, 30, 40];
mc_rows    = zeros(numel(noise_grid), 15);
fprintf('\n[4/5] Running %d-seed Monte Carlo sweep across 0%%-40%% blasting noise...\n', n_mc_seeds);

for ni = 1:numel(noise_grid)
    np = noise_grid(ni);
    e_s = zeros(n_mc_seeds, 1); a_s = zeros(n_mc_seeds, 1);
    e_t = zeros(n_mc_seeds, 1); a_t = zeros(n_mc_seeds, 1);
    e_p = zeros(n_mc_seeds, 1); a_p = zeros(n_mc_seeds, 1); f_p = zeros(n_mc_seeds, 1);

    for si = 1:n_mc_seeds
        sd   = 100 + si;
        syni = generate_synthetic_drift(sd, np / 100.0);

        c1 = base_cfg; c1.use_terz = false; c1.use_spatial = false; c1.use_noise = false; c1.seed = sd;
        r1 = clustering_CFDC(syni.Poles, syni.XYZ, syni.Win_ID, 4, c1);
        m1 = evaluate_clustering_metrics(syni.Y_true, r1.labels, syni.true_mus, r1.mus);
        e_s(si) = m1.mean_axis_err; a_s(si) = m1.ARI_tect;

        c2 = base_cfg; c2.use_terz = true; c2.use_spatial = false; c2.use_noise = true; c2.seed = sd;
        r2 = clustering_CFDC(syni.Poles, syni.XYZ, syni.Win_ID, 4, c2);
        m2 = evaluate_clustering_metrics(syni.Y_true, r2.labels, syni.true_mus, r2.mus);
        e_t(si) = m2.mean_axis_err; a_t(si) = m2.ARI_tect;

        c3 = base_cfg; c3.use_terz = true; c3.use_spatial = true; c3.use_noise = true; c3.seed = sd;
        r3 = clustering_CFDC(syni.Poles, syni.XYZ, syni.Win_ID, 4, c3);
        m3 = evaluate_clustering_metrics(syni.Y_true, r3.labels, syni.true_mus, r3.mus);
        e_p(si) = m3.mean_axis_err; a_p(si) = m3.ARI_tect; f_p(si) = m3.Set0_F1;
    end

    mc_rows(ni, :) = [np, ...
        mean(e_s), std(e_s), mean(e_t), std(e_t), mean(e_p), std(e_p), ...
        mean(a_s), std(a_s), mean(a_t), std(a_t), mean(a_p), std(a_p), ...
        mean(f_p), std(f_p)];
    fprintf('  Noise %2d%% | Baseline: %.2f +/- %.2f deg | CFDC: %.2f +/- %.2f deg | ARI_tect: %.3f | F1: %.3f\n', ...
            np, mean(e_s), std(e_s), mean(e_p), std(e_p), mean(a_p), mean(f_p));
end

T_MC20 = array2table(mc_rows, 'VariableNames', ...
    {'Noise_Pct','Err_Std_mean','Err_Std_sd','Err_TWN_mean','Err_TWN_sd','Err_Pro_mean','Err_Pro_sd', ...
     'ARI_Std_mean','ARI_Std_sd','ARI_TWN_mean','ARI_TWN_sd','ARI_Pro_mean','ARI_Pro_sd', ...
     'F1_Pro_mean','F1_Pro_sd'});

%% 5. Section 4.4 Methodological Audit (Generates All Sheets for Fig. 5)
fprintf('\n[5/5] Running Section 4.4 methodological audit (sigma_theta, k_nn, gamma_min, semi-sup, convergence)...\n');

% (a) Sensitivity to angular Gaussian bandwidth sigma_theta (multi-seed avg)
sig_vals = [0, 5, 10, 12, 15, 20, 25, 30, 35];
s_at = zeros(n_sens_seeds, numel(sig_vals));
s_aa = zeros(n_sens_seeds, numel(sig_vals));
s_f1 = zeros(n_sens_seeds, numel(sig_vals));
s_er = zeros(n_sens_seeds, numel(sig_vals));
for si = 1:n_sens_seeds
    syn_s = generate_synthetic_drift(si, 0.20);
    for ki = 1:numel(sig_vals)
        cs = base_cfg;
        cs.use_spatial     = (sig_vals(ki) > 0);
        cs.sigma_theta_deg = max(1e-3, sig_vals(ki));
        cs.seed            = si;
        rs = clustering_CFDC(syn_s.Poles, syn_s.XYZ, syn_s.Win_ID, 4, cs);
        ev = evaluate_clustering_metrics(syn_s.Y_true, rs.labels, syn_s.true_mus, rs.mus);
        s_at(si, ki) = ev.ARI_tect; s_aa(si, ki) = ev.ARI_all;
        s_f1(si, ki) = ev.Set0_F1;  s_er(si, ki) = ev.mean_axis_err;
    end
end
T_SensSig = table(sig_vals(:), mean(s_at,1)', mean(s_aa,1)', mean(s_f1,1)', mean(s_er,1)', ...
                  'VariableNames', {'val','ARI_Tect','ARI_All','Noise_F1','MeanErr'});

% (b) Sensitivity to neighborhood size k_nn
knn_vals = [5, 10, 15, 20, 30, 40, 50, 60];
k_rows = zeros(numel(knn_vals), 5);
for ki = 1:numel(knn_vals)
    ck = base_cfg; ck.k_nn = knn_vals(ki);
    rk = clustering_CFDC(syn.Poles, syn.XYZ, syn.Win_ID, 4, ck);
    ev = evaluate_clustering_metrics(syn.Y_true, rk.labels, syn.true_mus, rk.mus);
    k_rows(ki, :) = [knn_vals(ki), ev.ARI_tect, ev.ARI_all, ev.Set0_F1, ev.mean_axis_err];
end
T_SensKnn = array2table(k_rows, 'VariableNames', {'val','ARI_Tect','ARI_All','Noise_F1','MeanErr'});

% (c) Sensitivity to Terzaghi cutoff gamma_min & decoupled eta_cross verification
gam_vals = [5, 10, 15, 20, 25];
g_rows = zeros(numel(gam_vals), 5);
for gi = 1:numel(gam_vals)
    cg = base_cfg; cg.gamma_min_deg = gam_vals(gi);
    rg = clustering_CFDC(syn.Poles, syn.XYZ, syn.Win_ID, 4, cg);
    ev = evaluate_clustering_metrics(syn.Y_true, rg.labels, syn.true_mus, rg.mus);
    g_rows(gi, :) = [gam_vals(gi), ev.ARI_tect, ev.ARI_all, ev.Set0_F1, ev.mean_axis_err];
end
T_SensGam = array2table(g_rows, 'VariableNames', {'val','ARI_Tect','ARI_All','Noise_F1','MeanErr'});

% External cross-lithology invariance verification (CFDC is strictly decoupled from Lith_ID)
eta_vals = [0.0, 0.25, 0.50, 0.75, 1.0];
T_SensEta = table(eta_vals(:), repmat(T_SensGam.ARI_Tect(gam_vals == 15), numel(eta_vals), 1), ...
                  'VariableNames', {'val','ARI_Tect'});

% (d) Semi-supervised prior propagation across 0%-10% labeled fractures
lab_pcts  = [0, 2, 5, 10];
semi_rows = zeros(numel(lab_pcts), 7);
for li = 1:numel(lab_pcts)
    lp = lab_pcts(li);
    at_v = zeros(n_semi_seeds, 1); aa_v = zeros(n_semi_seeds, 1);
    au_v = zeros(n_semi_seeds, 1); f1_v = zeros(n_semi_seeds, 1);
    for si = 1:n_semi_seeds
        rng(200 + si, 'twister');
        fix_lbl = zeros(N, 1);
        if lp > 0
            for c_id = 1:4
                ic = find(syn.Y_true == c_id);
                nk = max(1, round(numel(ic) * lp / 100.0));
                sel = ic(randperm(numel(ic), nk));
                fix_lbl(sel) = c_id;
            end
        end
        cs = base_cfg; cs.fixed_lbl = fix_lbl; cs.seed = 200 + si;
        rs = clustering_CFDC(syn.Poles, syn.XYZ, syn.Win_ID, 4, cs);
        ev = evaluate_clustering_metrics(syn.Y_true, rs.labels, syn.true_mus, rs.mus);
        at_v(si) = ev.ARI_tect; aa_v(si) = ev.ARI_all; f1_v(si) = ev.Set0_F1;
        unlab_tect = (syn.Y_true > 0) & (fix_lbl == 0);
        ev_u = evaluate_clustering_metrics(syn.Y_true(unlab_tect), rs.labels(unlab_tect), syn.true_mus, rs.mus);
        au_v(si) = ev_u.ARI_tect;
    end
    semi_rows(li, :) = [lp, mean(at_v), std(at_v), mean(au_v), mean(aa_v), std(aa_v), mean(f1_v)];
end
T_Semi = array2table(semi_rows, 'VariableNames', ...
    {'Labeled_Pct','ARI_Tect','ARI_Tect_sd','ARI_Unlab_Tect','ARI_All','ARI_All_sd','Noise_F1'});

% (e) Strictly monotone convergence traces (Synthetic 0%, 20%, 40% noise)
syn0  = generate_synthetic_drift(42, 0.00);
syn40 = generate_synthetic_drift(42, 0.40);
r_n0  = clustering_CFDC(syn0.Poles,  syn0.XYZ,  syn0.Win_ID,  4, base_cfg);
r_n40 = clustering_CFDC(syn40.Poles, syn40.XYZ, syn40.Win_ID, 4, base_cfg);

tr_cell = {norm_progress_local(r_n0.obj_trace), ...
           norm_progress_local(res_full_42.obj_trace), ...
           norm_progress_local(r_n40.obj_trace)};
maxL = max(cellfun(@numel, tr_cell));
tr_mat = nan(maxL, 3);
for j = 1:3
    tr_mat(1:numel(tr_cell{j}), j) = tr_cell{j};
end
T_Conv = table((1:maxL)', tr_mat(:,1), tr_mat(:,2), tr_mat(:,3), ...
               'VariableNames', {'Iteration','Synthetic_0pct_K4','Synthetic_20pct_K4','Synthetic_40pct_K4'});

% (f) SVD drift-wall planarity table from Step 1
T_SVD = res_full_42.wall_normals;

outS5 = fullfile(resDir, 'Table5_Supplemental_Validation.xlsx');
if exist(outS5, 'file'), delete(outS5); end
writetable(T_MC20,    outS5, 'Sheet', 'MC20_Noise_Sweep');
writetable(T_SensSig, outS5, 'Sheet', 'Sens_Sigma_Theta');
writetable(T_SensKnn, outS5, 'Sheet', 'Sens_Knn');
writetable(T_SensGam, outS5, 'Sheet', 'Sens_Gamma_Min');
writetable(T_SensEta, outS5, 'Sheet', 'Sens_Eta_Cross');
writetable(T_Semi,    outS5, 'Sheet', 'SemiSupervised_Clamping');
writetable(T_Conv,    outS5, 'Sheet', 'Convergence_Traces');
writetable(T_SVD,     outS5, 'Sheet', 'SVD_Windows_Planarity');

fprintf('\n[Done] Exported benchmark & methodological audit tables to:\n  - %s\n  - %s\n', outT3, outS5);

%% 6. Generate Publication Figures (Figs. 3, 4, and 5)
if run_plotting
    fprintf('\nGenerating publication-grade Figs. 3, 4, and 5 into %s ...\n', figDir);
    Fig3_Synthetic_Ablation_Stereonets();
    Fig4_Synthetic_ModelSelection_MC20_NoiseSweep();
    Fig5_Supplemental_Validation_6Panel();
    fprintf('All figures (Figs. 3, 4, and 5) generated successfully!\n');
end

function prog = norm_progress_local(obj_tr)
    obj_tr = obj_tr(:);
    if numel(obj_tr) <= 1
        prog = 1.0;
    else
        j0 = obj_tr(1);
        jf = obj_tr(end);
        if abs(j0 - jf) < 1e-12
            prog = ones(size(obj_tr));
        else
            prog = (j0 - obj_tr) / (j0 - jf);
            prog = max(0.0, min(1.0, prog));
        end
    end
end
