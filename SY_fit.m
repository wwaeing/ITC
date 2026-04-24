clear all; clc; close all;

% =========================================================================
%  SY_fit.m — Satake-Yang ITC Fitting (2-state or 3-state superposition)
%
%  PHYSICAL BASIS
%  --------------
%  Fits the per-injection normalised differential heat (MicroCal NDH,
%  col 6) directly as an equilibrium quantity:
%
%    NDH_pred(i) = H_base + dH1*theta1(Cf(i)) + dH2*theta2(Cf(i))
%
%  where theta_j is the Satake-Yang (1976) fractional saturation for an
%  infinite cooperative lattice:
%
%    theta(Cf; K, u) = 0.5 * (1 + x / sqrt(x^2 + 4*u*K*Cf))
%    x = K*Cf*(u - 1) - 1
%
%    K  [M^-1]  intrinsic (non-cooperative) binding constant per site
%    u  [—]     nearest-neighbour cooperativity factor (u > 1: cooperative)
%    Ka = K*u   effective cooperative binding constant
%
%  The total ligand concentration after each injection is obtained as
%    Xt(i) = Phi(i) * Mt(i)    (col5 x col4)
%  which correctly uses the post-injection molar ratio, avoiding the
%  one-injection lag in col 3 of MicroCal output files.
%
%  MODEL CHOICE
%  ------------
%  SY1 (2-state, one CAC):
%    theta1 = SY(K1, u1, Cf)
%    NDH    = H_base + dH1*theta1
%    Parameters: [H_base, K1, u1, f1, dH1]   (5 free)
%
%  SY2 (3-state superposition, two independent CACs):
%    theta1 = SY(K1, u1, Cf)
%    theta2 = SY(K2, u2, Cf)
%    NDH    = H_base + dH1*theta1 + dH2*theta2
%    Mass balance: Xt = Cf + Mt*(f1*theta1 + f2*theta2)
%    Parameters: [H_base, K1, u1, f1, dH1, K2, u2, f2, dH2]   (9 free)
%
%  The two transitions in SY2 are fully INDEPENDENT (superposition), not
%  sequential/multiplicative.  They share only the free-ligand pool Cf,
%  coupling them through the joint mass balance.
%
%  THERMODYNAMICS
%    Ka_eff = K * u
%    DG     = -RT * ln(Ka_eff)
%    TDS    = dH - DG
%
%  OUTPUT
%    PDF figure  : SY1_<filename>.pdf  or  SY2_<filename>.pdf
%    Excel file  : SY1_<filename>.xlsx or  SY2_<filename>.xlsx
%      Sheet 1 "Fit data"      — injection-by-injection data + Xt column
%      Sheet 2 "Parameters"    — fitted parameters with 95% CI
%      Sheet 3 "Thermodynamics"— Ka, DG, TDS, R2, RMSE
%      Sheet 4 "Fit curve"     — dense model curve for re-plotting
% =========================================================================

fprintf('==============================================================\n');
fprintf('  Satake-Yang ITC Fitting  (SY1 / SY2)\n');
fprintf('==============================================================\n\n');

%% -----------------------------------------------------------------------
%  SECTION 0 — User inputs
% -----------------------------------------------------------------------
input_file = strtrim(input('Data file name (e.g. CTAB_37_15.xlsx): ', 's'));
if isempty(input_file), error('No file name entered.'); end
if ~isfile(input_file), error('File "%s" not found.', input_file); end

T_C = str2double(strtrim(input('Temperature in °C (e.g. 37): ', 's')));
if isnan(T_C), error('Invalid temperature.'); end
T_K = T_C + 273.15;

fprintf('\nModel:\n');
fprintf('  1 = SY1  —  2-state Satake-Yang  (one CAC, 5 parameters)\n');
fprintf('  2 = SY2  —  3-state superposition (two independent CACs, 9 parameters)\n');
model_choice = str2double(strtrim(input('Model [1 or 2]: ', 's')));
if ~ismember(model_choice, [1 2]), error('Invalid model choice. Enter 1 or 2.'); end
model_tag = sprintf('SY%d', model_choice);

n_skip_str = strtrim(input('Number of initial injections to exclude from fitting (0 = none): ', 's'));
n_skip = max(0, round(str2double(n_skip_str)));
if isnan(n_skip), n_skip = 0; end

[~, base_name] = fileparts(input_file);
pdf_name  = sprintf('%s_%s.pdf',  model_tag, base_name);
xlsx_name = sprintf('%s_%s.xlsx', model_tag, base_name);

fprintf('\nFile        : %s\n', input_file);
fprintf('Temperature : %.2f °C  (%.2f K)\n', T_C, T_K);
fprintf('Model       : %s\n', model_tag);
fprintf('Skip first  : %d injections\n', n_skip);
fprintf('PDF output  : %s\n', pdf_name);
fprintf('Excel output: %s\n\n', xlsx_name);

%% -----------------------------------------------------------------------
%  SECTION 1 — Physical constants
% -----------------------------------------------------------------------
cal_to_J = 4.184;
R_gas    = 8.314;   % J mol^-1 K^-1

%% -----------------------------------------------------------------------
%  SECTION 2 — Load data
%  Xt is computed as Phi*Mt (col5 x col4) to avoid the one-injection lag
%  present in col 3 of MicroCal output.  Col 3 carries Xt BEFORE injection
%  i; col5*col4 gives Xt AFTER injection i, which is the correct quantity.
% -----------------------------------------------------------------------
raw = readtable(input_file, 'VariableNamingRule', 'preserve');

raw_injv = raw{:,2};
if iscell(raw_injv), INJV_all = cellfun(@str2double, raw_injv);
else,                INJV_all = double(raw_injv); end

raw_ndh = raw{:,6};
if iscell(raw_ndh), NDH_all = cellfun(@str2double, raw_ndh);
else,               NDH_all = double(raw_ndh); end

Mt_all  = raw{:,4};   % [polymer] in cell after injection i, mM
Phi_all = raw{:,5};   % molar ratio Xt/Mt after injection i

% Compute Xt from molar ratio and Mt (correct, post-injection values)
Xt_all  = Phi_all .* Mt_all;   % mM

% Keep rows with valid numeric NDH and positive injection volume
valid = ~isnan(NDH_all) & ~isnan(INJV_all) & (INJV_all > 0) & ...
        ~isnan(Xt_all)  & ~isnan(Mt_all)   & (Mt_all > 0)  & (Xt_all >= 0);

Xt_use  = Xt_all(valid)  * 1e-3;   % M
Mt_use  = Mt_all(valid)  * 1e-3;   % M
XMt_use = Phi_all(valid);
NDH_use = NDH_all(valid);
N_total = sum(valid);

Q_exp = NDH_use * cal_to_J;   % J/mol

fprintf('Valid injections: %d\n', N_total);

% Fit mask
fit_mask = true(N_total, 1);
if n_skip > 0
    n_skip = min(n_skip, N_total - 1);
    fit_mask(1:n_skip) = false;
    fprintf('Injections 1-%d excluded from fitting (shown as grey on plot).\n\n', n_skip);
else
    fprintf('All injections included in fitting.\n\n');
end
N_fit = sum(fit_mask);

%% -----------------------------------------------------------------------
%  SECTION 3 — Auto-detect initial parameter estimates
%  Operates on the fit subset only to avoid artefact contamination.
%  Two curve shapes are handled:
%    Type A (peak-then-descent): dH1 > 0, dH2 < 0
%    Type B (dip-then-recovery): dH1 < 0, dH2 > 0
% -----------------------------------------------------------------------
Q_fit  = Q_exp(fit_mask);
Xt_fit = Xt_use(fit_mask);
sm     = smooth_3pt(Q_fit);

NDH_base  = mean(Q_fit(1:min(5, N_fit)));
NDH_final = mean(Q_fit(max(1, N_fit-4):N_fit));
[~, idx_max] = max(sm);
[~, idx_min] = min(sm);

if idx_min < idx_max
    curve_type = 'B';
    NDH_peak   = sm(idx_min);
    tmp = find(sm <= NDH_base + 0.5*(NDH_peak - NDH_base), 1, 'first');
    ic1 = pick_default(tmp, max(1, idx_min-2));
    tmp = find(sm(idx_min:end) >= NDH_peak + 0.5*(NDH_final - NDH_peak), 1);
    ic2 = min(pick_default(tmp + idx_min - 1, round((idx_min+N_fit)/2)), N_fit);
else
    curve_type = 'A';
    NDH_peak   = sm(idx_max);
    tmp = find(sm >= NDH_base + 0.5*(NDH_peak - NDH_base), 1, 'first');
    ic1 = pick_default(tmp, max(1, idx_max-3));
    tmp = find(sm(idx_max:end) <= NDH_peak + 0.5*(NDH_final - NDH_peak), 1);
    ic2 = min(pick_default(tmp + idx_max - 1, round((idx_max+N_fit)/2)), N_fit);
end

Xt_cac1 = max(Xt_fit(ic1), 1e-9);
Xt_cac2 = max(Xt_fit(ic2), 1e-9);
K1_0    = 1 / Xt_cac1;
K2_0    = 1 / Xt_cac2;
dH1_0   = NDH_peak - NDH_base;
dH2_0   = NDH_final - NDH_peak;

fprintf('Auto-estimated initial parameters (curve type %s):\n', curve_type);
fprintf('  H_base ~ %.0f J/mol\n', NDH_base);
fprintf('  dH1    ~ %.0f J/mol  |  dH2 ~ %.0f J/mol\n', dH1_0, dH2_0);
fprintf('  K1 seed ~ %.2e M^-1  (Xt_CAC1 = %.3f mM)\n', K1_0, Xt_cac1*1e3);
fprintf('  K2 seed ~ %.2e M^-1  (Xt_CAC2 = %.3f mM)\n\n', K2_0, Xt_cac2*1e3);

%% -----------------------------------------------------------------------
%  SECTION 4 — Bounds and initial parameter vector
% -----------------------------------------------------------------------
lsq_opts = optimoptions('lsqcurvefit', ...
    'Display',                'off', ...
    'MaxFunctionEvaluations', 50000, ...
    'MaxIterations',          10000, ...
    'FunctionTolerance',      1e-13, ...
    'StepTolerance',          1e-13, ...
    'OptimalityTolerance',    1e-13);

if model_choice == 1
    % SY1:  P = [H_base, K1, u1, f1, dH1]
    LB = [-1e5,  1e0, 1.0, 0.01, -1e5];
    UB = [ 1e5,  1e9, 1e6,   50,  1e5];
    P0 = [NDH_base, K1_0, 10.0, 1.0, dH1_0];
else
    % SY2:  P = [H_base, K1, u1, f1, dH1, K2, u2, f2, dH2]
    LB = [-1e5,  1e0, 1.0, 0.01, -1e5,  1e0, 1.0, 0.01, -1e5];
    UB = [ 1e5,  1e9, 1e6,   50,  1e5,  1e9, 1e6,   50,  1e5];
    P0 = [NDH_base, K1_0, 10.0, 2.0, dH1_0, K2_0, 10.0, 4.0, dH2_0];
end
P0 = max(LB, min(UB, P0));

%% -----------------------------------------------------------------------
%  SECTION 5 — Multi-start fitting
% -----------------------------------------------------------------------
model_fn = @(P, ~) sy_masked(P, Xt_use, Mt_use, fit_mask, model_choice);

K1_grid = K1_0 * logspace(-1.5, 1.5, 5);
u_grid  = [2.0, 20.0, 200.0, 2000.0];

if model_choice == 1
    n_starts = numel(K1_grid) * numel(u_grid);
    fprintf('Multi-start SY1 fitting (%d starts) ...\n', n_starts);
    best_rn = Inf; P_fit = P0;
    for K1_s = K1_grid
        for u_s = u_grid
            ps    = P0;
            ps(2) = min(max(K1_s, LB(2)), UB(2));
            ps(3) = u_s;
            ps    = max(LB, min(UB, ps));
            try
                [p_t, rn_t] = lsqcurvefit(model_fn, ps, ...
                    Xt_use(fit_mask), Q_exp(fit_mask), LB, UB, lsq_opts);
                if rn_t < best_rn, best_rn = rn_t; P_fit = p_t; end
            catch; end
        end
    end
else
    K2_grid  = K2_0 * logspace(-1.5, 1.5, 5);
    n_starts = numel(K1_grid) * numel(K2_grid) * numel(u_grid);
    fprintf('Multi-start SY2 fitting (%d starts) ...\n', n_starts);
    best_rn = Inf; P_fit = P0;
    for K1_s = K1_grid
        for K2_s = K2_grid
            for u_s = u_grid
                ps    = P0;
                ps(2) = min(max(K1_s, LB(2)), UB(2));
                ps(6) = min(max(K2_s, LB(6)), UB(6));
                ps(3) = u_s;  ps(7) = u_s;
                ps    = max(LB, min(UB, ps));
                try
                    [p_t, rn_t] = lsqcurvefit(model_fn, ps, ...
                        Xt_use(fit_mask), Q_exp(fit_mask), LB, UB, lsq_opts);
                    if rn_t < best_rn, best_rn = rn_t; P_fit = p_t; end
                catch; end
            end
        end
    end
end
fprintf('Best RSS : %.4e J^2/mol^2\n\n', best_rn);

%% -----------------------------------------------------------------------
%  SECTION 6 — Final refinement and 95% confidence intervals
% -----------------------------------------------------------------------
[P_fit, resnorm, ~, ~, ~, ~, J_fit] = lsqcurvefit(model_fn, P_fit, ...
    Xt_use(fit_mask), Q_exp(fit_mask), LB, UB, lsq_opts);

try
    sig2   = resnorm / max(N_fit - numel(P_fit), 1);
    C_cov  = sig2 * inv(full(J_fit' * J_fit));   %#ok<MINV>
    P_ci95 = 1.96 * sqrt(abs(diag(C_cov)))';
catch
    P_ci95 = NaN(1, numel(P_fit));
    warning('Jacobian CI calculation failed; CIs set to NaN.');
end

%% -----------------------------------------------------------------------
%  SECTION 6b — Enforce CAC1 < CAC2 ordering  (SY2 only)
%
%  The superposition model treats both transitions symmetrically, so the
%  optimizer may return K1 < K2 (i.e. CAC1 midpoint > CAC2 midpoint).
%  We detect this by comparing the two transition midpoints (the Xt value
%  where theta_i = 0.5) and swap the two parameter blocks if needed.
%  The fit quality is unchanged — only the labelling is corrected.
% -----------------------------------------------------------------------
if model_choice == 2
    Xt_m1 = find_midpoint(P_fit, Xt_use, Mt_use, 1, 2);
    Xt_m2 = find_midpoint(P_fit, Xt_use, Mt_use, 2, 2);
    % Swap if CAC1 midpoint is larger than CAC2, or if CAC1 is NaN
    do_swap = false;
    if isnan(Xt_m1) && ~isnan(Xt_m2)
        do_swap = true;
    elseif ~isnan(Xt_m1) && ~isnan(Xt_m2) && Xt_m1 > Xt_m2
        do_swap = true;
    end
    if do_swap
        % Swap parameter blocks [K1,u1,f1,dH1] <-> [K2,u2,f2,dH2]
        P_fit  = [P_fit(1), P_fit(6:9), P_fit(2:5)];
        P_ci95 = [P_ci95(1), P_ci95(6:9), P_ci95(2:5)];
        fprintf('Note: transitions swapped so that CAC1 < CAC2.\n\n');
    end
end

%% -----------------------------------------------------------------------
%  SECTION 7 — Predictions and goodness-of-fit statistics
% -----------------------------------------------------------------------
Q_pred_all = sy_full(P_fit, Xt_use, Mt_use, model_choice);

SS_res_fit = sum((Q_pred_all(fit_mask) - Q_exp(fit_mask)).^2);
SS_tot_fit = sum((Q_exp(fit_mask) - mean(Q_exp(fit_mask))).^2);
R2_fit     = 1 - SS_res_fit / max(SS_tot_fit, eps);
RMSE_fit   = sqrt(SS_res_fit / N_fit);

SS_res_all = sum((Q_pred_all - Q_exp).^2);
SS_tot_all = sum((Q_exp - mean(Q_exp)).^2);
R2_all     = 1 - SS_res_all / max(SS_tot_all, eps);

%% -----------------------------------------------------------------------
%  SECTION 8 — Extract parameters and compute thermodynamics
% -----------------------------------------------------------------------
H_base_fit = P_fit(1);
K1_fit     = P_fit(2);
u1_fit     = P_fit(3);
f1_fit     = P_fit(4);
dH1_fit    = P_fit(5);
Ka1_eff    = K1_fit * u1_fit;
DG1        = -R_gas * T_K * log(Ka1_eff);
TDS1       = dH1_fit - DG1;

if model_choice == 2
    K2_fit  = P_fit(6);
    u2_fit  = P_fit(7);
    f2_fit  = P_fit(8);
    dH2_fit = P_fit(9);
    Ka2_eff = K2_fit * u2_fit;
    DG2     = -R_gas * T_K * log(Ka2_eff);
    TDS2    = dH2_fit - DG2;
end

%% -----------------------------------------------------------------------
%  SECTION 9 — Console output
% -----------------------------------------------------------------------
fprintf('\n');
fprintf('╔══════════════════════════════════════════════════════════════╗\n');
fprintf('║  %s Satake-Yang ITC Results                              ║\n', model_tag);
fprintf('╠══════════════════════════════════════════════════════════════╣\n');
fprintf('║  Temperature = %.2f °C  (%.2f K)                        ║\n', T_C, T_K);
fprintf('║  File        = %-44s  ║\n', base_name);
fprintf('╠══════════════════════════════════════════════════════════════╣\n');
fprintf('║  H_base = %+10.2f J/mol  (%+8.2f cal/mol)         ║\n', H_base_fit, H_base_fit/cal_to_J);
fprintf('╠══════════════════════════════════════════════════════════════╣\n');
fprintf('║  Transition 1  (CAC1)                                        ║\n');
fprintf('║  K1      = %10.4e M^-1   ± %.3e                  ║\n', K1_fit, P_ci95(2));
fprintf('║  u1      = %10.4e        ± %.3e                  ║\n', u1_fit, P_ci95(3));
fprintf('║  Ka1_eff = K1*u1 = %.4e M^-1                        ║\n', Ka1_eff);
fprintf('║  f1      = %10.4f  (stoichiometry coefficient)         ║\n', f1_fit);
fprintf('║  dH1     = %+10.2f J/mol  (%+8.2f cal/mol)         ║\n', dH1_fit, dH1_fit/cal_to_J);
fprintf('║  DG1     = %+10.2f J/mol  (%+.3f kJ/mol)          ║\n', DG1, DG1/1e3);
fprintf('║  TDS1    = %+10.2f J/mol                                 ║\n', TDS1);
if model_choice == 2
    fprintf('╠══════════════════════════════════════════════════════════════╣\n');
    fprintf('║  Transition 2  (CAC2)                                        ║\n');
    fprintf('║  K2      = %10.4e M^-1   ± %.3e                  ║\n', K2_fit, P_ci95(6));
    fprintf('║  u2      = %10.4e        ± %.3e                  ║\n', u2_fit, P_ci95(7));
    fprintf('║  Ka2_eff = K2*u2 = %.4e M^-1                        ║\n', Ka2_eff);
    fprintf('║  f2      = %10.4f  (stoichiometry coefficient)         ║\n', f2_fit);
    fprintf('║  dH2     = %+10.2f J/mol  (%+8.2f cal/mol)         ║\n', dH2_fit, dH2_fit/cal_to_J);
    fprintf('║  DG2     = %+10.2f J/mol  (%+.3f kJ/mol)          ║\n', DG2, DG2/1e3);
    fprintf('║  TDS2    = %+10.2f J/mol                                 ║\n', TDS2);
end
fprintf('╠══════════════════════════════════════════════════════════════╣\n');
fprintf('║  R^2  (fitted inj.)  = %.6f                            ║\n', R2_fit);
fprintf('║  R^2  (all inj.)     = %.6f                            ║\n', R2_all);
fprintf('║  RMSE                = %.2f J/mol  (%.2f cal/mol)     ║\n', RMSE_fit, RMSE_fit/cal_to_J);
fprintf('╚══════════════════════════════════════════════════════════════╝\n\n');

%% -----------------------------------------------------------------------
%  SECTION 10 — Dense fit curve for smooth plotting
% -----------------------------------------------------------------------
Xt_dense  = linspace(min(Xt_use)*0.95, max(Xt_use)*1.02, 600)';
Mt_dense  = interp1(Xt_use, Mt_use,  Xt_dense, 'linear', 'extrap');
XMt_dense = interp1(Xt_use, XMt_use, Xt_dense, 'linear', 'extrap');
Xt_dense_mM = Xt_dense * 1e3;

Q_dense = sy_full(P_fit, Xt_dense, Mt_dense, model_choice);

if model_choice == 1
    [th1_d] = solve_theta_SY1(P_fit, Xt_dense, Mt_dense);
    Q_cac1_comp = H_base_fit + dH1_fit .* th1_d;
else
    [th1_d, th2_d] = solve_thetas_SY2(P_fit, Xt_dense, Mt_dense);
    Q_cac1_comp = H_base_fit + dH1_fit .* th1_d;
    Q_cac2_comp = H_base_fit + dH1_fit .* th1_d + dH2_fit .* th2_d;
end

resid_kJ = (Q_exp - Q_pred_all) / 1000;

% Transition midpoints (theta = 0.5)
Xt_mid1 = find_midpoint(P_fit, Xt_use, Mt_use, 1, model_choice);
XMt_mid1 = NaN;
if ~isnan(Xt_mid1)
    XMt_mid1 = interp1(Xt_use, XMt_use, Xt_mid1, 'linear', 'extrap');
end
if model_choice == 2
    Xt_mid2  = find_midpoint(P_fit, Xt_use, Mt_use, 2, model_choice);
    XMt_mid2 = NaN;
    if ~isnan(Xt_mid2)
        XMt_mid2 = interp1(Xt_use, XMt_use, Xt_mid2, 'linear', 'extrap');
    end
end

%% -----------------------------------------------------------------------
%  SECTION 11 — Publication figure (Nature single-column, 89 mm)
% -----------------------------------------------------------------------
col_black      = [0.000 0.000 0.000];
col_vermillion = [0.835 0.169 0.000];
col_sky        = [0.204 0.525 0.741];
col_blgreen    = [0.000 0.620 0.451];
col_orange     = [0.902 0.624 0.000];
col_grey       = [0.600 0.600 0.600];

fig_w = 89 / 25.4;   fig_h = 82 / 25.4;
fig = figure('Units','inches','Position',[1 1 fig_w fig_h], ...
    'Color','white','PaperUnits','inches', ...
    'PaperSize',[fig_w fig_h],'PaperPosition',[0 0 fig_w fig_h]);

ml=0.155; mr=0.025; mb=0.115; mt=0.040; gap=0.055;
h_res  = 0.18;
h_main = 1 - mt - mb - gap - h_res;

ax_main = axes('Parent',fig,'Units','normalized', ...
    'Position',[ml, mb+gap+h_res, 1-ml-mr, h_main]);
ax_res  = axes('Parent',fig,'Units','normalized', ...
    'Position',[ml, mb, 1-ml-mr, h_res]);

% ---- Main panel ---------------------------------------------------------
axes(ax_main); hold(ax_main,'on');
yline(ax_main, 0, 'Color',col_grey,'LineWidth',0.5,'HandleVisibility','off');

if model_choice == 1
    h_c1  = plot(ax_main, XMt_dense, Q_cac1_comp/1000, '--', ...
        'Color',col_sky, 'LineWidth',0.75);
    h_fit = plot(ax_main, XMt_dense, Q_dense/1000, '-', ...
        'Color',col_vermillion, 'LineWidth',1.0);
else
    h_c1  = plot(ax_main, XMt_dense, Q_cac1_comp/1000, '--', ...
        'Color',col_sky,     'LineWidth',0.75);
    h_c2  = plot(ax_main, XMt_dense, Q_cac2_comp/1000, ':', ...
        'Color',col_blgreen, 'LineWidth',0.75);
    h_fit = plot(ax_main, XMt_dense, Q_dense/1000, '-', ...
        'Color',col_vermillion, 'LineWidth',1.0);
end

if n_skip > 0
    plot(ax_main, XMt_use(~fit_mask), Q_exp(~fit_mask)/1000, 's', ...
        'Color',col_grey,'MarkerFaceColor','none','MarkerSize',3.5, ...
        'LineWidth',0.5,'HandleVisibility','off');
end
h_dat = plot(ax_main, XMt_use(fit_mask), Q_exp(fit_mask)/1000, 'o', ...
    'Color',col_black,'MarkerFaceColor','none','MarkerSize',3.5,'LineWidth',0.5);

% CAC marker lines
if ~isnan(XMt_mid1)
    xline(ax_main, XMt_mid1, '--','Color',col_sky,'LineWidth',0.5, ...
        'HandleVisibility','off');
    text(ax_main, XMt_mid1, 0, ' CAC_1', 'FontSize',5.5, ...
        'FontName','Helvetica','Color',col_sky, ...
        'VerticalAlignment','bottom','HorizontalAlignment','left', ...
        'Interpreter','tex','Units','data');
end
if model_choice == 2 && ~isnan(XMt_mid2)
    xline(ax_main, XMt_mid2, '--','Color',col_blgreen,'LineWidth',0.5, ...
        'HandleVisibility','off');
    text(ax_main, XMt_mid2, 0, ' CAC_2', 'FontSize',5.5, ...
        'FontName','Helvetica','Color',col_blgreen, ...
        'VerticalAlignment','bottom','HorizontalAlignment','left', ...
        'Interpreter','tex','Units','data');
end

ylabel(ax_main,'\DeltaH_{obs} (kJ mol^{-1})','FontSize',7, ...
    'FontName','Helvetica','Interpreter','tex');

if n_skip > 0
    dat_label = sprintf('Data  (n=%d, %d skipped)', N_fit, n_skip);
else
    dat_label = sprintf('Data  (n=%d)', N_total);
end

if model_choice == 1
    legend(ax_main, [h_dat, h_fit, h_c1], ...
        {dat_label, sprintf('%s fit  (R^{2} = %.4f)', model_tag, R2_fit), ...
         'CAC_1 component'}, ...
        'FontSize',6,'FontName','Helvetica','Box','off', ...
        'Location','northeast','Interpreter','tex');
else
    legend(ax_main, [h_dat, h_fit, h_c1, h_c2], ...
        {dat_label, sprintf('%s fit  (R^{2} = %.4f)', model_tag, R2_fit), ...
         'CAC_1 component','CAC_2 component'}, ...
        'FontSize',6,'FontName','Helvetica','Box','off', ...
        'Location','northeast','Interpreter','tex');
end

% Parameter annotation (top-right, inside axes)
if model_choice == 1
    ann_str = sprintf(['\itK\rm_1 = %.2e M^{-1},  \itu\rm_1 = %.1f\n' ...
                       '\Delta\itH\rm_1 = %+.0f J mol^{-1}\n' ...
                       'RMSE = %.1f cal mol^{-1},  T = %.1f \circC'], ...
        K1_fit, u1_fit, dH1_fit, RMSE_fit/cal_to_J, T_C);
else
    ann_str = sprintf(['\itK\rm_1 = %.2e M^{-1},  \itu\rm_1 = %.1f\n' ...
                       '\itK\rm_2 = %.2e M^{-1},  \itu\rm_2 = %.1f\n' ...
                       '\Delta\itH\rm_1 = %+.0f J mol^{-1}\n' ...
                       '\Delta\itH\rm_2 = %+.0f J mol^{-1}\n' ...
                       'RMSE = %.1f cal mol^{-1},  T = %.1f \circC'], ...
        K1_fit, u1_fit, K2_fit, u2_fit, dH1_fit, dH2_fit, ...
        RMSE_fit/cal_to_J, T_C);
end
text(ax_main, max(XMt_use)*1.01, min(Q_exp)/1e3, ann_str, ...
    'FontSize',5.0,'FontName','Helvetica', ...
    'HorizontalAlignment','right','VerticalAlignment','bottom', ...
    'Interpreter','tex','BackgroundColor',[1 1 1 0.85], ...
    'EdgeColor',[0.75 0.75 0.75],'LineWidth',0.4,'Margin',2);

set(ax_main,'FontSize',6,'FontName','Helvetica','TickDir','out', ...
    'TickLength',[0.020 0.020],'LineWidth',0.5,'Box','off', ...
    'XColor','k','YColor','k','XLim',[0, max(XMt_use)*1.04], ...
    'XTickLabel',{});
hold(ax_main,'off');

% ---- Residual panel -----------------------------------------------------
axes(ax_res); hold(ax_res,'on');
yline(ax_res, 0,'Color',col_grey,'LineWidth',0.5);
pos_mask = resid_kJ >= 0;
if any(pos_mask)
    plot(ax_res, XMt_use(pos_mask), resid_kJ(pos_mask), 'o', ...
        'Color',col_black,'MarkerFaceColor',col_black, ...
        'MarkerSize',1.8,'LineWidth',0.3);
end
if any(~pos_mask)
    plot(ax_res, XMt_use(~pos_mask), resid_kJ(~pos_mask), 'o', ...
        'Color',col_vermillion,'MarkerFaceColor',col_vermillion, ...
        'MarkerSize',1.8,'LineWidth',0.3);
end
r_max  = max(abs(resid_kJ)) * 1.4;
if r_max < 0.02, r_max = 0.02; end
r_tick = round(r_max * 0.6, 2);
xlabel(ax_res,'[S]_T / [P]_T','FontSize',7,'FontName','Helvetica','Interpreter','tex');
ylabel(ax_res,'\DeltaH_{res}','FontSize',6,'FontName','Helvetica','Interpreter','tex');
set(ax_res,'FontSize',6,'FontName','Helvetica','TickDir','out', ...
    'TickLength',[0.060 0.060],'LineWidth',0.5,'Box','off', ...
    'XColor','k','YColor','k','XLim',[0, max(XMt_use)*1.04], ...
    'YLim',[-r_max, r_max],'YTick',[-r_tick, 0, r_tick]);
hold(ax_res,'off');

linkaxes([ax_main, ax_res],'x');

exportgraphics(fig, pdf_name, 'ContentType','vector','BackgroundColor','white');
fprintf('Figure saved : %s\n', pdf_name);

%% -----------------------------------------------------------------------
%  SECTION 12 — Excel output
% -----------------------------------------------------------------------

% ---- Sheet 1: Fit data (injection-by-injection) ------------------------
if model_choice == 1
    [th1_data] = solve_theta_SY1(P_fit, Xt_use, Mt_use);
    regime = repmat({'pre-CAC'}, N_total, 1);
    regime(th1_data >= 0.05 & th1_data <= 0.95) = {'CAC1 transition'};
    regime(th1_data > 0.95)                      = {'post-CAC1 baseline'};

    sheet1 = table( ...
        (1:N_total)', XMt_use, Xt_use*1e3, Mt_use*1e3, ...
        Q_exp/cal_to_J, Q_pred_all/cal_to_J, (Q_exp-Q_pred_all)/cal_to_J, ...
        th1_data, regime, ~fit_mask, ...
        'VariableNames', { ...
            'Injection','MolarRatio_Xt_Mt','Xt_mM','Mt_mM', ...
            'NDH_exp_cal_mol','NDH_fit_cal_mol','Residual_cal_mol', ...
            'theta1_CAC1','Regime','Excluded_from_fit'});
else
    [th1_data, th2_data] = solve_thetas_SY2(P_fit, Xt_use, Mt_use);
    regime = repmat({'pre-CAC'}, N_total, 1);
    in_c1  = th1_data >= 0.05 & th1_data <= 0.95;
    in_c2  = th2_data >= 0.05 & th2_data <= 0.95;
    regime(in_c1 & ~in_c2)              = {'CAC1 transition'};
    regime(in_c2 & ~in_c1)              = {'CAC2 transition'};
    regime(in_c1 &  in_c2)              = {'overlap'};
    regime(th1_data > 0.95 & th2_data < 0.05) = {'inter-CAC plateau'};
    regime(th2_data > 0.95)             = {'post-CAC2 baseline'};

    sheet1 = table( ...
        (1:N_total)', XMt_use, Xt_use*1e3, Mt_use*1e3, ...
        Q_exp/cal_to_J, Q_pred_all/cal_to_J, (Q_exp-Q_pred_all)/cal_to_J, ...
        th1_data, th2_data, regime, ~fit_mask, ...
        'VariableNames', { ...
            'Injection','MolarRatio_Xt_Mt','Xt_mM','Mt_mM', ...
            'NDH_exp_cal_mol','NDH_fit_cal_mol','Residual_cal_mol', ...
            'theta1_CAC1','theta2_CAC2','Regime','Excluded_from_fit'});
end
writetable(sheet1, xlsx_name, 'Sheet','Fit data');

% ---- Sheet 2: Parameters -----------------------------------------------
if model_choice == 1
    pnames = {'H_base';'K1';'u1';'f1';'dH1'};
    pdesc  = {'Baseline enthalpy (J/mol)'; ...
              'CAC1 intrinsic binding constant (M^-1)'; ...
              'CAC1 cooperativity factor u'; ...
              'CAC1 stoichiometry coefficient'; ...
              'CAC1 enthalpy amplitude (J/mol)'};
else
    pnames = {'H_base';'K1';'u1';'f1';'dH1';'K2';'u2';'f2';'dH2'};
    pdesc  = {'Baseline enthalpy (J/mol)'; ...
              'CAC1 intrinsic binding constant (M^-1)'; ...
              'CAC1 cooperativity factor u'; ...
              'CAC1 stoichiometry coefficient'; ...
              'CAC1 enthalpy amplitude (J/mol)'; ...
              'CAC2 intrinsic binding constant (M^-1)'; ...
              'CAC2 cooperativity factor u'; ...
              'CAC2 stoichiometry coefficient'; ...
              'CAC2 enthalpy amplitude (J/mol)'};
end
sheet2 = table(pnames, pdesc, P_fit(:), P_ci95(:), P_fit(:)/cal_to_J, P_ci95(:)/cal_to_J, ...
    'VariableNames',{'Parameter','Description', ...
                     'Value_J_mol','CI95_J_mol','Value_cal_mol','CI95_cal_mol'});
writetable(sheet2, xlsx_name, 'Sheet','Parameters');

% ---- Sheet 3: Thermodynamics -------------------------------------------
if model_choice == 1
    thermo_n = {'Ka1_eff';'DG1';'TDS1';'dH1'; ...
                'R2_fit';'R2_all';'RMSE_cal_mol';'T_K'};
    thermo_u = {'M^-1';'J/mol';'J/mol';'J/mol'; ...
                'dimless';'dimless';'cal/mol';'K'};
    thermo_v = [Ka1_eff; DG1; TDS1; dH1_fit; ...
                R2_fit; R2_all; RMSE_fit/cal_to_J; T_K];
else
    thermo_n = {'Ka1_eff';'Ka2_eff';'DG1';'DG2';'TDS1';'TDS2';'dH1';'dH2'; ...
                'R2_fit';'R2_all';'RMSE_cal_mol';'T_K'};
    thermo_u = {'M^-1';'M^-1';'J/mol';'J/mol';'J/mol';'J/mol';'J/mol';'J/mol'; ...
                'dimless';'dimless';'cal/mol';'K'};
    thermo_v = [Ka1_eff; Ka2_eff; DG1; DG2; TDS1; TDS2; dH1_fit; dH2_fit; ...
                R2_fit; R2_all; RMSE_fit/cal_to_J; T_K];
end
sheet3 = table(thermo_n, thermo_u, thermo_v, ...
    'VariableNames',{'Quantity','Unit','Value'});
writetable(sheet3, xlsx_name, 'Sheet','Thermodynamics');

% ---- Sheet 4: Dense fit curve (for re-plotting in Origin, etc.) --------
if model_choice == 1
    th1_dense = solve_theta_SY1(P_fit, Xt_dense, Mt_dense);
    sheet4 = table(XMt_dense, Xt_dense_mM, Q_dense/cal_to_J, ...
        Q_cac1_comp/cal_to_J, th1_dense, ...
        'VariableNames',{'MolarRatio_Xt_Mt','Xt_mM', ...
                         'NDH_total_cal_mol','NDH_CAC1_cal_mol','theta1_CAC1'});
else
    th1_dense = th1_d;
    th2_dense = th2_d;
    sheet4 = table(XMt_dense, Xt_dense_mM, Q_dense/cal_to_J, ...
        Q_cac1_comp/cal_to_J, Q_cac2_comp/cal_to_J, th1_dense, th2_dense, ...
        'VariableNames',{'MolarRatio_Xt_Mt','Xt_mM', ...
                         'NDH_total_cal_mol','NDH_CAC1_cal_mol','NDH_CAC2_cal_mol', ...
                         'theta1_CAC1','theta2_CAC2'});
end
writetable(sheet4, xlsx_name, 'Sheet','Fit curve');

fprintf('Excel saved  : %s  (sheets: Fit data | Parameters | Thermodynamics | Fit curve)\n', xlsx_name);
fprintf('\nDone.\n');


%% =========================================================================
%  LOCAL FUNCTIONS
%% =========================================================================

% -------------------------------------------------------------------------
%  SY THETA (scalar K and u, vectorised over Cf)
%  Satake & Yang (1976) Biopolymers Eq. 3, infinite-chain limit.
%    theta = 0.5*{1 + x/sqrt(x^2 + 4*u*K*Cf)},  x = K*Cf*(u-1) - 1
%  Equivalent to Zimm-Bragg for N -> inf.
% -------------------------------------------------------------------------
function th = sy_theta(Cf, K, u)
    Cf   = max(Cf(:), 1e-30);
    x    = K .* Cf .* (u - 1) - 1;
    disc = max(x.^2 + 4 .* u .* K .* Cf, 1e-300);
    th   = 0.5 .* (1 + x ./ sqrt(disc));
    th   = min(max(th, 0), 1);
end

% -------------------------------------------------------------------------
%  ANALYTICAL d(theta)/d(Cf)
%  Exact derivative of the SY isotherm:
%    d(th)/d(Cf) = u*K*((u-1)*K*Cf + 1) / disc^(3/2)
% -------------------------------------------------------------------------
function dth = sy_dtheta_dCf(Cf, K, u)
    Cf   = max(Cf(:), 1e-30);
    x    = K .* Cf .* (u - 1) - 1;
    disc = max(x.^2 + 4 .* u .* K .* Cf, 1e-300);
    dddc = 2 .* x .* K .* (u-1) + 4 .* u .* K;
    dth  = 0.5 .* (K.*(u-1)./sqrt(disc) - x.*dddc ./ (2.*disc.^1.5));
end

% -------------------------------------------------------------------------
%  NEWTON SOLVER — SY1 (2-state) mass balance
%  Solves:  Xt = Cf + Mt*f1*theta1(K1,u1,Cf)
%  Initial guess: Cf = Xt/(1 + K1*u1*Mt*f1)  (accounts for approx binding)
%  40 iterations, quadratic convergence.
% -------------------------------------------------------------------------
function Cf = solve_Cf_SY1(Xt, Mt, K1, u1, f1)
    Xt = Xt(:);  Mt = Mt(:);
    Cf = max(Xt ./ (1 + K1.*u1.*f1.*Mt), 1e-15);
    for iter = 1:40
        Cf   = max(Cf, 1e-15);
        th1  = sy_theta(Cf, K1, u1);
        dth1 = sy_dtheta_dCf(Cf, K1, u1);
        F    = Cf + Mt.*f1.*th1 - Xt;
        dF   = 1  + Mt.*f1.*dth1;
        step = F ./ max(abs(dF), 1e-30);
        Cf   = Cf - step;
        Cf   = max(min(Cf, Xt), 1e-15);
        if max(abs(step)) < 1e-13 * max(Xt), break; end
    end
    Cf = max(Cf, 1e-15);
end

% -------------------------------------------------------------------------
%  NEWTON SOLVER — SY2 (3-state superposition) joint mass balance
%  Solves:  Xt = Cf + Mt*(f1*theta1 + f2*theta2)
%  Initial guess: Cf = Xt/(1 + (Ka1*f1 + Ka2*f2)*Mt)
% -------------------------------------------------------------------------
function Cf = solve_Cf_SY2(Xt, Mt, K1, u1, f1, K2, u2, f2)
    Xt = Xt(:);  Mt = Mt(:);
    Cf = max(Xt ./ (1 + (K1.*u1.*f1 + K2.*u2.*f2).*Mt), 1e-15);
    for iter = 1:40
        Cf   = max(Cf, 1e-15);
        th1  = sy_theta(Cf, K1, u1);
        th2  = sy_theta(Cf, K2, u2);
        dth1 = sy_dtheta_dCf(Cf, K1, u1);
        dth2 = sy_dtheta_dCf(Cf, K2, u2);
        F    = Cf + Mt.*(f1.*th1 + f2.*th2) - Xt;
        dF   = 1  + Mt.*(f1.*dth1 + f2.*dth2);
        step = F ./ max(abs(dF), 1e-30);
        Cf   = Cf - step;
        Cf   = max(min(Cf, Xt), 1e-15);
        if max(abs(step)) < 1e-13 * max(Xt), break; end
    end
    Cf = max(Cf, 1e-15);
end

% -------------------------------------------------------------------------
%  SY1 theta wrapper (returns theta1 array)
% -------------------------------------------------------------------------
function th1 = solve_theta_SY1(P, Xt, Mt)
    K1 = P(2);  u1 = P(3);  f1 = P(4);
    Cf = solve_Cf_SY1(Xt, Mt, K1, u1, f1);
    th1 = sy_theta(Cf, K1, u1);
end

% -------------------------------------------------------------------------
%  SY2 theta wrapper (returns theta1 and theta2 arrays)
% -------------------------------------------------------------------------
function [th1, th2] = solve_thetas_SY2(P, Xt, Mt)
    K1 = P(2);  u1 = P(3);  f1 = P(4);
    K2 = P(6);  u2 = P(7);  f2 = P(8);
    Cf = solve_Cf_SY2(Xt, Mt, K1, u1, f1, K2, u2, f2);
    th1 = sy_theta(Cf, K1, u1);
    th2 = sy_theta(Cf, K2, u2);
end

% -------------------------------------------------------------------------
%  FULL MODEL — predicted NDH (J/mol) over all data points
%  NDH_pred(i) = H_base + dH1*theta1(Cf(i)) [+ dH2*theta2(Cf(i))]
%  No differential/volume tracking — fits equilibrium NDH directly.
% -------------------------------------------------------------------------
function Q = sy_full(P, Xt, Mt, mc)
    H_base = P(1);  dH1 = P(5);
    if mc == 1
        th1 = solve_theta_SY1(P, Xt, Mt);
        Q   = H_base + dH1 .* th1;
    else
        dH2 = P(9);
        [th1, th2] = solve_thetas_SY2(P, Xt, Mt);
        Q   = H_base + dH1 .* th1 + dH2 .* th2;
    end
end

% -------------------------------------------------------------------------
%  MASKED MODEL — returns only fit-subset rows (for lsqcurvefit)
% -------------------------------------------------------------------------
function Qm = sy_masked(P, Xt, Mt, mask, mc)
    Q  = sy_full(P, Xt, Mt, mc);
    Qm = Q(mask);
end

% -------------------------------------------------------------------------
%  FIND TRANSITION MIDPOINT (theta_i = 0.5) by linear interpolation
% -------------------------------------------------------------------------
function Xt_mid = find_midpoint(P, Xt, Mt, which_trans, mc)
    if mc == 1
        th = solve_theta_SY1(P, Xt, Mt);
    else
        [th1, th2] = solve_thetas_SY2(P, Xt, Mt);
        if which_trans == 1, th = th1; else, th = th2; end
    end
    idx = find(diff(th > 0.5) ~= 0, 1);
    if isempty(idx)
        Xt_mid = NaN;
    else
        Xt_mid = interp1(th(idx:idx+1), Xt(idx:idx+1), 0.5);
    end
end

% -------------------------------------------------------------------------
%  SMOOTH_3PT — edge-aware 3-point moving average
% -------------------------------------------------------------------------
function y = smooth_3pt(y)
    N = length(y);
    for i = 2:N-1
        y(i) = (y(i-1) + y(i) + y(i+1)) / 3;
    end
end

% -------------------------------------------------------------------------
%  PICK_DEFAULT — return expr if non-empty, otherwise default
% -------------------------------------------------------------------------
function val = pick_default(expr, default)
    if isempty(expr), val = default; else, val = expr; end
end
