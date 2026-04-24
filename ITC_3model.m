%% ITC_COMBINED_FIT.m
% =========================================================================
% Combined ITC Data Fitting Script
%
% Supported models:
%   1 – MNIS : Multiple Non-Interacting Sites (independent binding)
%              n=1 : single-site (one Kb, one dHb, stoichiometry n)
%              n=2 : two independent non-identical sites (KA, KB, dHA, dHB)
%   2 – DBM  : Differential Binding Model (cumulative stability constants)
%              n=1 : one binding step  (beta1, dH1, N, dH_dil)
%              n=2 : two binding steps (beta1, beta2, dH1, dH2, N, dH_dil)
%   3 – SY   : Satake-Yang cooperative lattice model (authentic S&Y 1976 Eq. 3)
%              2-state: Ku, u, dHb, dH_dil
%              3-state: K1, u1, f1, K2, u2, f2, dHb, dH_dil
%
% Data file format (tab- or space-delimited text / CSV):
%   Col 1: DH     (raw heat per injection, cal/mol – not used by fit engine)
%   Col 2: INJV   (injection volume per shot, µL)
%   Col 3: [L]    (total ligand in cell BEFORE injection i, mM) — lagged by 1!
%                  Do NOT pass col3 directly as Xt to any model.
%   Col 4: [M]    (total macromolecule in cell after injection i, mM)
%   Col 5: L/M    (molar ratio Xt/Mt AFTER injection i — use for x-axis)
%   Col 6: NDH    (per-injection normalised differential heat, cal/mol injectant)
%   Col 7: corr   (blank/dilution correction term, cal/mol)  [8-col files]
%   Col 8: NDH_c  (blank-corrected per-injection differential heat, cal/mol) [8-col files]
%
% The correct total ligand concentration AFTER injection i:
%   Xt(i) = Phi(i) * M_M(i)    [col5 × col4, in M after unit conversion]
% This is computed internally and used by all models.
%
% All models fit the per-injection normalised differential heat (J/mol injectant).
% For SY, the model is dH_b * Mt * f * d(theta)/d(Xt) + dH_dil (see sy2_itc / sy3_itc).
%
% All internal calculations use SI units (M, L, J/mol).
% =========================================================================

clear; clc; close all;

%% -----------------------------------------------------------------------
%  STEP 1 – DATA FILE
% -----------------------------------------------------------------------
fileName = input('Enter data file name (with extension, e.g. data.txt): ', 's');
T_C      = input('Enter temperature (°C): ');
T_K      = T_C + 273.15;

if ~isfile(fileName)
    error('File "%s" not found in the current directory.', fileName);
end

data = readmatrix(fileName);
nCols = size(data, 2);
if nCols < 6
    error('Expected at least 6 columns: DH  INJV(uL)  [L]_mM  [M]_mM  L/M  NDH_cal/mol');
end

% ---- Raw columns -------------------------------------------------------
INJV_uL  = data(:, 2);   % per-injection volume (µL)
M_mM     = data(:, 4);   % macromolecule in cell after injection i (mM)
Phi_raw  = data(:, 5);   % molar ratio Xt/Mt AFTER injection i

% Col 8 (blank-corrected) is preferred; col 6 used if only 6 columns.
if nCols >= 8
    NDH_cal = data(:, 8);
    fprintf('  8-column file: using col 8 (blank-corrected differential heat).\n');
else
    NDH_cal = data(:, 6);
    fprintf('  6-column file: using col 6 as differential heat.\n');
end

% ---- Unit conversions --------------------------------------------------
CAL2J  = 4.184;
INJV_L = INJV_uL * 1e-6;   % µL -> L
M_M    = M_mM    * 1e-3;   % mM -> M
NDH_J  = NDH_cal * CAL2J;  % cal/mol -> J/mol (per-injection differential heat)

% Correct total ligand in cell AFTER injection i:
%   col3 is Xt lagged by one injection; use Phi*M_M instead.
Xt_M = Phi_raw .* M_M;     % total [L] in cell after injection i (M)

% ---- Remove non-finite rows -------------------------------------------
valid  = isfinite(M_M) & isfinite(NDH_J) & isfinite(Xt_M) & M_M > 0 & INJV_L > 0 & Xt_M > 0;
INJV_L = INJV_L(valid);
M_M    = M_M(valid);
Phi    = Phi_raw(valid);
NDH_J  = NDH_J(valid);
Xt_M   = Xt_M(valid);

fprintf('\nLoaded %d valid data points from "%s" (T = %.1f °C = %.2f K).\n', ...
        sum(valid), fileName, T_C, T_K);
fprintf('Xt range : %.2f – %.2f µM\n', min(Xt_M)*1e6, max(Xt_M)*1e6);
fprintf('Mt range : %.2f – %.2f µM\n', min(M_M)*1e6,  max(M_M)*1e6);

% ---- Discard initial injections -----------------------------------------
% The first injection(s) of an ITC experiment are often unreliable due to
% diffusion across the syringe needle during equilibration.  Discarding
% them avoids biasing the fit baseline.
n_discard = input(sprintf('  Number of initial injections to discard from fitting [0–%d, default 0]: ', ...
                           length(NDH_J)));
if isempty(n_discard) || ~isnumeric(n_discard)
    n_discard = 0;
end
n_discard = max(0, min(round(n_discard), length(NDH_J) - 3));  % keep at least 3 points

if n_discard > 0
    fprintf('  Discarding first %d injection(s) from fit (kept for plotting).\n', n_discard);
end

% Fit arrays (may be a subset); plot arrays always use the full set.
idx_fit  = (n_discard + 1 : length(NDH_J))';
Xt_fit   = Xt_M(idx_fit);
M_fit    = M_M(idx_fit);
NDH_fit  = NDH_J(idx_fit);
xdata    = {Xt_fit, M_fit};   % {total ligand in cell, macromolecule in cell} both in M

%% -----------------------------------------------------------------------
%  STEP 2 – MODEL SELECTION
% -----------------------------------------------------------------------
fprintf('\nAvailable models:\n');
fprintf('  1 – MNIS  (Multiple Non-Interacting Sites, independent binding)\n');
fprintf('  2 – DBM   (Differential Binding Model, cumulative beta constants)\n');
fprintf('  3 – SY    (Satake-Yang cooperative lattice model)\n');
modelChoice = input('Select model [1/2/3]: ');

if ~ismember(modelChoice, [1 2 3])
    error('Invalid model choice. Enter 1, 2, or 3.');
end

%% -----------------------------------------------------------------------
%  STEP 3 – n CHOICE  (MNIS and DBM only; SY has no n prompt)
% -----------------------------------------------------------------------
n_sites = NaN;

if modelChoice == 1 || modelChoice == 2
    nChoice = input('Enter number of binding sites / steps (1 or 2): ');
    if ~ismember(nChoice, [1 2])
        error('Only n = 1 or n = 2 is supported for this model.');
    end
    n_sites = nChoice;
end

%% -----------------------------------------------------------------------
%  STEP 4 – FITTING
% -----------------------------------------------------------------------
R = 8.314; % J mol^-1 K^-1

switch modelChoice

    % ====================================================================
    case 1  % ---- MNIS ---------------------------------------------------
    % ====================================================================
    % n=1: Wiseman et al. (1989) analytical isotherm.
    %   dQ/dn_L = (dHb/2)*[1 + (1-r-s)/sqrt((1+r+s)^2 - 4r)]
    %   r = [L]/(n_st*[M]),   s = 1/(n_st*Kb*[M])
    %
    % n=2: Superposition of two independent single-site curves,
    %   weighted by fractional affinity (Velazquez-Campoy & Freire 2005):
    %   dQ = (KA*dQ_A + KB*dQ_B)/(KA + KB)

        % -- Auto-seed from data features (same logic as DBM/SY) ----------
        dH_early = mean(NDH_fit(1:min(4,end)));
        dH_late  = mean(NDH_fit(max(1,end-3):end));
        NDH_half = 0.5*(dH_early + dH_late);
        [~, idx_h] = min(abs(NDH_fit - NDH_half));
        Xt_h = Xt_fit(min(idx_h,end));
        logK_mnis = log10(max(1/Xt_h, 1));

        if n_sites == 1
            fprintf('\n--- MNIS n=1: fitting [dHb, Kb, n_stoich] ---\n');
            fitfun = @(p, X) mnis1_model(p, X);
            p0 = [dH_early,  10^logK_mnis, 1.0];
            lb = [-1e8,      1e-3,          0.01];
            ub = [ 1e8,      1e13,         10  ];
        else
            fprintf('\n--- MNIS n=2: fitting [log10(KA), dHA, log10(KB), dHB, N] ---\n');
            fitfun = @(p, X) mnis2_model(p, X);
            p0 = [logK_mnis,    dH_early,  logK_mnis+2, dH_early*0.5, 1.0];
            lb = [0,           -1e8,        0,          -1e8,          0.1];
            ub = [14,           1e8,       14,           1e8,         10  ];
        end

        opts = optimoptions('lsqcurvefit', 'Display', 'iter', ...
                            'MaxFunctionEvaluations', 1e4);
        [pfit, resnorm, ~] = lsqcurvefit(fitfun, p0, xdata, NDH_fit, lb, ub, opts);
        Qfit     = fitfun(pfit, {Xt_M, M_M});   % evaluate over ALL points for plot
        residual = NDH_J - Qfit;

        fprintf('\n=== MNIS n=%d Fitted Parameters ===\n', n_sites);
        if n_sites == 1
            dHb = pfit(1); Kb = pfit(2); n_fit = pfit(3);
            dG  = -R * T_K * log(Kb);
            dS  = (dHb - dG) / T_K;
            fprintf('  dHb    = %+.4g J/mol  (%+.4g kcal/mol)\n', dHb, dHb/1e3/CAL2J);
            fprintf('  Kb     = %.4g M^-1\n',  Kb);
            fprintf('  Kd     = %.4g µM\n',    1/Kb*1e6);
            fprintf('  n      = %.4f\n',        n_fit);
            fprintf('  dG     = %+.4g J/mol\n', dG);
            fprintf('  dS     = %+.4g J mol^-1 K^-1\n', dS);
        else
            KA = 10^pfit(1); dHA = pfit(2);
            KB = 10^pfit(3); dHB = pfit(4); N = pfit(5);
            dGA = -R*T_K*log(KA); dSA = (dHA-dGA)/T_K;
            dGB = -R*T_K*log(KB); dSB = (dHB-dGB)/T_K;
            fprintf('  N (stoichiometry factor) = %.4f\n', N);
            fprintf('  Site A: log10(K)=%.3f  Kd=%.3g µM  dH=%+.4g J/mol  dG=%+.4g  dS=%+.4g\n', ...
                    pfit(1), 1/KA*1e6, dHA, dGA, dSA);
            fprintf('  Site B: log10(K)=%.3f  Kd=%.3g µM  dH=%+.4g J/mol  dG=%+.4g  dS=%+.4g\n', ...
                    pfit(3), 1/KB*1e6, dHB, dGB, dSB);
        end
        fprintf('  RSS = %.4g J^2 mol^-2\n', resnorm);
        plotLabel = sprintf('MNIS n=%d', n_sites);
        plotColor  = 'b';

    % ====================================================================
    case 2  % ---- DBM ----------------------------------------------------
    % ====================================================================
    % Grand canonical partition function:
    %   P_M([X]) = sum_{i=0}^{n} beta_i*[X]^i,  beta_0 = 1
    % Mean ligation:     Nbar = d(ln P_M)/d(ln[X])
    % Binding capacity:  B    = dNbar/d(ln[X])
    % Differential heat (Eq. S30):
    %   dQ = [N*M_T*sum_i(dH_i*alpha_i*(i-Nbar)) + N*dH_dil*[X]]
    %        / ([X] + N*M_T*B)
    %
    % f_active has been removed from DBM n=1: it is exactly redundant with N
    % (both scale the effective macromolecule concentration in the mass balance),
    % creating an unidentifiable flat ridge that defeats the optimizer.

        % -- Auto-seed enthalpy and Ka from data features ------------------
        dH1_seed   = mean(NDH_fit(1 : min(4, end)));      % early plateau ≈ dHb
        dHdil_seed = mean(NDH_fit(max(1, end-3) : end));  % late plateau  ≈ dH_dil
        NDH_mid    = 0.5 * (dH1_seed + dHdil_seed);
        [~, idx_mid] = min(abs(NDH_fit - NDH_mid));
        Xt_mid_dbm = Xt_fit(min(idx_mid, end));
        logK_seed  = log10(max(1/Xt_mid_dbm, 1));

        lsq_opts_dbm_ms = optimoptions('lsqcurvefit', ...
            'Display',                'off', ...
            'MaxFunctionEvaluations', 30000, ...
            'MaxIterations',          5000,  ...
            'FunctionTolerance',      1e-12, ...
            'StepTolerance',          1e-12);
        lsq_opts_dbm = optimoptions('lsqcurvefit', ...
            'Display',                'iter', ...
            'MaxFunctionEvaluations', 30000, ...
            'MaxIterations',          5000,  ...
            'FunctionTolerance',      1e-12, ...
            'StepTolerance',          1e-12);

        if n_sites == 1
            % P = [log10(beta1), dH1, N, dH_dil]
            % f_active removed — use N alone for stoichiometry
            fprintf('\n--- DBM n=1: fitting [log10(beta1), dH1, N, dH_dil] ---\n');
            fitfun = @(p, X) dbm_n1_model(p, X);
            p0 = [logK_seed, dH1_seed,  1.0, dHdil_seed];
            lb = [0,        -1e8,       0.1, -1e8      ];
            ub = [14,        1e8,       5.0,  1e8      ];

            % Multi-start over log10(beta) and N
            logK_grid = logK_seed + (-2:1:2);
            N_grid    = [0.5, 1.0, 1.5, 2.0];
            best_rn   = Inf;  pfit_ms = p0;
            fprintf('  Multi-start fitting (%d starts)...\n', numel(logK_grid)*numel(N_grid));
            for lk = logK_grid
                for Ns = N_grid
                    ps = max(lb, min(ub, [lk, dH1_seed, Ns, dHdil_seed]));
                    try
                        [pt, rnt] = lsqcurvefit(fitfun, ps, xdata, NDH_fit, lb, ub, lsq_opts_dbm_ms);
                        if rnt < best_rn, best_rn = rnt; pfit_ms = pt; end
                    catch; end
                end
            end
        else
            % P = [log10(beta1), log10(beta2), dH1, dH2, N, dH_dil]
            fprintf('\n--- DBM n=2: fitting [log10(beta1), log10(beta2), dH1, dH2, N, dH_dil] ---\n');
            fitfun = @(p, X) dbm_n2_model(p, X);
            p0 = [logK_seed, logK_seed+2, dH1_seed, dH1_seed*0.5, 1.0, dHdil_seed];
            lb = [0,    0,    -1e8, -1e8,  0.1, -1e8];
            ub = [14,  14,     1e8,  1e8,  5.0,  1e8];

            logK2_grid = logK_seed + (0:2:4);
            N_grid2    = [0.5, 1.0, 2.0];
            best_rn    = Inf;  pfit_ms = p0;
            fprintf('  Multi-start fitting (%d starts)...\n', numel(logK2_grid)*numel(N_grid2));
            for lk2 = logK2_grid
                for Ns = N_grid2
                    ps = max(lb, min(ub, [logK_seed, lk2, dH1_seed, dH1_seed*0.5, Ns, dHdil_seed]));
                    try
                        [pt, rnt] = lsqcurvefit(fitfun, ps, xdata, NDH_fit, lb, ub, lsq_opts_dbm_ms);
                        if rnt < best_rn, best_rn = rnt; pfit_ms = pt; end
                    catch; end
                end
            end
        end

        [pfit, resnorm, ~] = lsqcurvefit(fitfun, pfit_ms, xdata, NDH_fit, lb, ub, lsq_opts_dbm);
        Qfit     = fitfun(pfit, {Xt_M, M_M});   % evaluate over ALL points for plot
        residual = NDH_J - Qfit;

        fprintf('\n=== DBM n=%d Fitted Parameters ===\n', n_sites);
        if n_sites == 1
            beta1 = 10^pfit(1);
            dG1   = -R * T_K * log(beta1);
            fprintf('  log10(beta1) = %.4f  (beta1=%.4g M^-1, Kd=%.4g µM)\n', ...
                    pfit(1), beta1, 1/beta1*1e6);
            fprintf('  dH1          = %+.4g J/mol  (%+.4g kcal/mol)\n', pfit(2), pfit(2)/4184);
            fprintf('  N            = %.4f\n',         pfit(3));
            fprintf('  dH_dil       = %+.4g J/mol\n', pfit(4));
            fprintf('  dG1          = %+.4g J/mol\n', dG1);
            fprintf('  dS1          = %+.4g J mol^-1 K^-1\n', (pfit(2)-dG1)/T_K);
        else
            beta1 = 10^pfit(1); beta2 = 10^pfit(2);
            K_step1 = beta1;
            K_step2 = beta2 / beta1;
            fprintf('  log10(beta1) = %.4f  (beta1=%.4g M^-1)\n', pfit(1), beta1);
            fprintf('  log10(beta2) = %.4f  (beta2=%.4g M^-2)\n', pfit(2), beta2);
            fprintf('  dH1          = %+.4g J/mol\n', pfit(3));
            fprintf('  dH2          = %+.4g J/mol\n', pfit(4));
            fprintf('  N            = %.4f\n',         pfit(5));
            fprintf('  dH_dil       = %+.4g J/mol\n', pfit(6));
            fprintf('\n  -- Stepwise constants --\n');
            fprintf('  K_step1 = beta1       = %.4g M^-1 (log10=%.3f)\n', K_step1, log10(K_step1));
            fprintf('  K_step2 = beta2/beta1 = %.4g M^-1 (log10=%.3f)\n', K_step2, log10(K_step2));
            fprintf('  Cooperativity K_step2/K_step1 = %.4f\n', K_step2/K_step1);
        end
        fprintf('  RSS  = %.4g J^2 mol^-2  (n_fit = %d)\n', resnorm, length(NDH_fit));
        fprintf('  RMSE = %.4g J/mol\n', sqrt(resnorm / length(NDH_fit)));
        plotLabel = sprintf('DBM n=%d', n_sites);
        plotColor  = 'r';

    % ====================================================================
    case 3  % ---- Satake-Yang --------------------------------------------
    % ====================================================================
    % Cooperative binding to a 1D polymer lattice (Satake & Yang 1976).
    %
    % ISOTHERM — Satake & Yang (1976) Biopolymers 15:2263, Eq. 3:
    %
    %   theta(Cf) = 0.5*{ 1 + [Ku*Cf*(u-1) - 1] /
    %                         sqrt([Ku*Cf*(u-1)-1]^2 + 4*u*Ku*Cf) }
    %
    % ITC OBSERVABLE — per-injection normalised differential heat:
    %
    %   NDH = (dHb - dH_dil) * Mt * f * d(theta)/d(Xt) + dH_dil
    %
    % where d(theta)/d(Xt) follows from the chain rule through the mass
    % balance Xt = Cf + Mt*f*theta:
    %
    %   d(theta)/d(Xt) = [d(theta)/d(Cf)] / [1 + Mt*f * d(theta)/d(Cf)]
    %
    % Physical meaning:
    %   Ku  (M^-1) : intrinsic binding constant per lattice site
    %   u          : nearest-neighbour cooperativity (u>1: cooperative)
    %   Ka = Ku*u  : effective cooperative constant
    %   dHb (J/mol): molar binding enthalpy per site
    %   dH_dil     : injection baseline / dilution heat
    %   f          : stoichiometry (sites per M molecule); default=1 for 2-state
    %
    % Sub-models (both use sy2_itc / sy3_itc):
    %   2-state : [Ku, u, dHb, dH_dil]          — 4 parameters
    %   3-state : [K1,u1,f1, K2,u2,f2, dHb1, dHb2, dH_dil]  — 9 parameters

        fprintf('\n--- Satake-Yang model ---\n');

        fprintf('  Sub-model:\n');
        fprintf('    1 = 2-state  (one cooperative transition, 4 parameters)\n');
        fprintf('    2 = 3-state  (two sequential transitions, 9 parameters)\n');
        sy_states = input('  Sub-model [1 or 2]: ');
        if ~ismember(sy_states, [1 2])
            error('Enter 1 or 2 for the Satake-Yang sub-model.');
        end

        lsq_opts = optimoptions('lsqcurvefit', ...
            'Display',                'off', ...
            'MaxFunctionEvaluations', 50000, ...
            'MaxIterations',          10000, ...
            'FunctionTolerance',      1e-13, ...
            'StepTolerance',          1e-13, ...
            'OptimalityTolerance',    1e-13);

        % ------------------------------------------------------------------
        % Auto-seed from the differential NDH_J curve.
        %   dHb0    : binding enthalpy ~ early plateau of NDH_J (theta~0,
        %             nearly all injected L binds => NDH ≈ dHb)
        %   dH_dil0 : baseline heat    ~ late plateau of NDH_J (sites saturated)
        %   Inflection of |NDH_J| vs Xt gives the transition midpoint:
        %             Xt_mid ≈ 1/Ka (loose) or ≈ Mt (tight binding)
        % ------------------------------------------------------------------
        NDH_sm   = smooth3pt(NDH_J);
        dHb0     = mean(NDH_J(1 : min(4, end)));
        dH_dil0  = mean(NDH_J(max(1, end-3) : end));

        % Largest |slope| of NDH vs Xt locates the transition midpoint
        dNDH_dXt = diff(NDH_sm) ./ max(diff(Xt_M), 1e-15);
        [~, idx_infl] = max(abs(dNDH_dXt));
        Xt_mid   = Xt_M(min(idx_infl, end));
        Ka0_est  = 1 / max(Xt_mid, 1e-9);

        if sy_states == 1
            % ---- 2-STATE ------------------------------------------------
            % P = [Ku, u, dHb, dH_dil]
            fprintf('\n--- SY 2-state: fitting [Ku, u, dHb, dH_dil] ---\n');
            fprintf('  y-data: %d points (discarded first %d)\n', length(NDH_fit), n_discard);

            % Bounds: Ku (1e0–1e10), u (0.5–1e5), enthalpies (±1e8 J/mol)
            LB2 = [1e0,  0.5, -1e8, -1e8];
            UB2 = [1e10, 1e5,  1e8,  1e8];

            model2 = @(P, X) sy2_itc(P, X{1}, X{2});

            % Multi-start grid: Ka = Ku*u spans the estimate; u from modest to very cooperative
            Ka_grid = Ka0_est .* logspace(-1.5, 1.5, 6);
            u_grid  = [1, 5, 50, 500, 5000, 5e4];
            best_rn = Inf;
            u_seed0  = 100;
            pfit_ms = max(LB2, min(UB2, [Ka0_est/u_seed0, u_seed0, dHb0, dH_dil0]));
            fprintf('  Multi-start fitting (%d starts)...\n', numel(Ka_grid)*numel(u_grid));
            for Ka_s = Ka_grid
                for u_s = u_grid
                    Ku_s = max(Ka_s / u_s, LB2(1));
                    ps   = max(LB2, min(UB2, [Ku_s, u_s, dHb0, dH_dil0]));
                    try
                        [pt, rnt] = lsqcurvefit(model2, ps, xdata, NDH_fit, LB2, UB2, lsq_opts);
                        if rnt < best_rn, best_rn = rnt; pfit_ms = pt; end
                    catch; end
                end
            end
            [pfit, resnorm, ~, ~, ~, ~, J_fit] = lsqcurvefit(model2, pfit_ms, ...
                xdata, NDH_fit, LB2, UB2, lsq_opts);
            Qfit     = sy2_itc(pfit, Xt_M, M_M);   % full range for plot
            residual = NDH_J - Qfit;

            Ku_fit  = pfit(1);  u_fit   = pfit(2);
            dHb_fit = pfit(3);  dHdil_fit = pfit(4);
            Ka_eff  = Ku_fit * u_fit;
            dG_eff  = -R * T_K * log(Ka_eff);
            TdS_eff = dHb_fit - dG_eff;
            try
                s2   = resnorm / max(length(NDH_fit) - 4, 1);
                ci95 = 1.96 * sqrt(abs(diag(s2 * inv(full(J_fit'*J_fit)))))';
            catch
                ci95 = NaN(1, 4);
            end

            fprintf('\n=== Satake-Yang 2-state Fitted Parameters ===\n');
            fprintf('  Ku (intrinsic) = %.4g M^-1  ± %.3g\n', Ku_fit,    ci95(1));
            fprintf('  u  (cooperat.) = %.4g        ± %.3g\n', u_fit,     ci95(2));
            fprintf('  Ka = Ku*u      = %.4g M^-1   (log10 = %.3f)\n',    Ka_eff, log10(Ka_eff));
            fprintf('  Kd = 1/Ka      = %.4g µM\n',  1/Ka_eff * 1e6);
            fprintf('  dHb (binding)  = %+.4g J/mol  (%+.4g kcal/mol)  ± %.3g\n', ...
                    dHb_fit, dHb_fit/4184, ci95(3));
            fprintf('  dH_dil (base.) = %+.4g J/mol  ± %.3g\n', dHdil_fit, ci95(4));
            fprintf('  --- Thermodynamics (Ka-based) ---\n');
            fprintf('  dG             = %+.4g J/mol\n', dG_eff);
            fprintf('  TdS            = %+.4g J/mol\n', TdS_eff);
            fprintf('  RSS            = %.4g J^2 mol^-2  (n_fit = %d)\n', resnorm, length(NDH_fit));
            fprintf('  RMSE           = %.4g J/mol\n', sqrt(resnorm / length(NDH_fit)));
            plotLabel = 'Satake-Yang 2-state';

        else
            % ---- 3-STATE ------------------------------------------------
            % P = [K1, u1, f1,  K2, u2, f2,  dHb1, dHb2, dH_dil]
            fprintf('\n--- SY 3-state: fitting [K1,u1,f1, K2,u2,f2, dHb1, dHb2, dH_dil] ---\n');
            fprintf('  y-data: %d points (discarded first %d)\n', length(NDH_fit), n_discard);

            % Find two transition midpoints from two largest features in dNDH/dXt
            [~, sort_idx] = sort(abs(dNDH_dXt), 'descend');
            idx_tr1 = min(sort_idx(1), length(Xt_M));
            idx_tr2 = idx_tr1;
            for si = 2:length(sort_idx)
                if abs(sort_idx(si) - idx_tr1) > 3
                    idx_tr2 = min(sort_idx(si), length(Xt_M));
                    break;
                end
            end
            if idx_tr2 == idx_tr1
                idx_tr2 = min(idx_tr1 + max(1, floor(length(Xt_M)/4)), length(Xt_M));
            end
            if idx_tr1 > idx_tr2, [idx_tr1, idx_tr2] = deal(idx_tr2, idx_tr1); end

            Ka1_0 = 1 / max(Xt_M(idx_tr1), 1e-9);
            Ka2_0 = 1 / max(Xt_M(idx_tr2), 1e-9);
            dHb1_0 = dHb0;
            dHb2_0 = dH_dil0 - dHb0;  % rough split of total enthalpy range

            LB3 = [1e0, 0.5, 0.01,  1e0, 0.5, 0.01,  -1e8, -1e8, -1e8];
            UB3 = [1e10, 1e5, 10,   1e10, 1e5, 10,     1e8,  1e8,  1e8];

            model3 = @(P, X) sy3_itc(P, X{1}, X{2});

            K1_grid  = Ka1_0 .* logspace(-1.5, 1.5, 5);
            K2_grid  = Ka2_0 .* logspace(-1.5, 1.5, 5);
            u_grid3  = [10, 100, 1000];
            best_rn  = Inf;
            pfit_ms  = max(LB3, min(UB3, [Ka1_0,100,1, Ka2_0,100,1, dHb1_0,dHb2_0,dH_dil0]));
            fprintf('  Multi-start fitting (%d starts)...\n', ...
                    numel(K1_grid)*numel(K2_grid)*numel(u_grid3));
            for k1s = K1_grid
                for k2s = K2_grid
                    for us = u_grid3
                        ps = max(LB3, min(UB3, [k1s,us,1, k2s,us,1, dHb1_0,dHb2_0,dH_dil0]));
                        try
                            [pt, rnt] = lsqcurvefit(model3, ps, xdata, NDH_fit, LB3, UB3, lsq_opts);
                            if rnt < best_rn, best_rn = rnt; pfit_ms = pt; end
                        catch; end
                    end
                end
            end
            [pfit, resnorm, ~, ~, ~, ~, J_fit] = lsqcurvefit(model3, pfit_ms, ...
                xdata, NDH_fit, LB3, UB3, lsq_opts);
            Qfit     = sy3_itc(pfit, Xt_M, M_M);   % full range for plot
            residual = NDH_J - Qfit;

            K1f=pfit(1);  u1f=pfit(2);  f1f=pfit(3);
            K2f=pfit(4);  u2f=pfit(5);  f2f=pfit(6);
            dHb1f=pfit(7); dHb2f=pfit(8); dHdilf=pfit(9);
            Ka1 = K1f*u1f;  Ka2 = K2f*u2f;
            dG1 = -R*T_K*log(Ka1);  TdS1 = dHb1f - dG1;
            dG2 = -R*T_K*log(Ka2);  TdS2 = dHb2f - dG2;
            try
                s2   = resnorm / max(length(NDH_fit) - 9, 1);
                ci95 = 1.96 * sqrt(abs(diag(s2 * inv(full(J_fit'*J_fit)))))';
            catch
                ci95 = NaN(1, 9);
            end

            fprintf('\n=== Satake-Yang 3-state Fitted Parameters ===\n');
            fprintf('  dH_dil (baseline) = %+.4g J/mol\n', dHdilf);
            fprintf('  --- Transition 1 ---\n');
            fprintf('  K1 (intrin.)   = %.4g M^-1  ± %.3g\n',  K1f,   ci95(1));
            fprintf('  u1 (coop.)     = %.4g        ± %.3g\n',  u1f,   ci95(2));
            fprintf('  f1 (stoich.)   = %.4f        ± %.3g\n',  f1f,   ci95(3));
            fprintf('  Ka1 = K1*u1    = %.4g M^-1   (log10 = %.3f)\n', Ka1, log10(Ka1));
            fprintf('  Kd1 = 1/Ka1    = %.4g µM\n',  1/Ka1*1e6);
            fprintf('  dHb1 (binding) = %+.4g J/mol  (%+.4g kcal/mol)\n', dHb1f, dHb1f/4184);
            fprintf('  dG1 (Ka-based) = %+.4g J/mol\n', dG1);
            fprintf('  TdS1           = %+.4g J/mol\n', TdS1);
            fprintf('  --- Transition 2 ---\n');
            fprintf('  K2 (intrin.)   = %.4g M^-1  ± %.3g\n',  K2f,   ci95(4));
            fprintf('  u2 (coop.)     = %.4g        ± %.3g\n',  u2f,   ci95(5));
            fprintf('  f2 (stoich.)   = %.4f        ± %.3g\n',  f2f,   ci95(6));
            fprintf('  Ka2 = K2*u2    = %.4g M^-1   (log10 = %.3f)\n', Ka2, log10(Ka2));
            fprintf('  Kd2 = 1/Ka2    = %.4g µM\n',  1/Ka2*1e6);
            fprintf('  dHb2 (binding) = %+.4g J/mol  (%+.4g kcal/mol)\n', dHb2f, dHb2f/4184);
            fprintf('  dG2 (Ka-based) = %+.4g J/mol\n', dG2);
            fprintf('  TdS2           = %+.4g J/mol\n', TdS2);
            fprintf('  RSS            = %.4g J^2 mol^-2  (n_fit = %d)\n', resnorm, length(NDH_fit));
            fprintf('  RMSE           = %.4g J/mol\n', sqrt(resnorm / length(NDH_fit)));
            plotLabel = 'Satake-Yang 3-state';
        end
        plotColor  = 'm';
end

%% -----------------------------------------------------------------------
%  STEP 5 – PLOTS
% -----------------------------------------------------------------------
fig1 = figure;
fig1.Units    = 'inches';
fig1.Position = [1 1 4.5 4];
hold on;
% Discarded points shown as open grey circles (excluded from fit)
if n_discard > 0
    plot(Phi(1:n_discard), NDH_J(1:n_discard), 'o', ...
         'Color', [0.6 0.6 0.6], 'MarkerFaceColor', 'none', ...
         'DisplayName', sprintf('Discarded (n=%d)', n_discard));
end
% Fitted points
plot(Phi(n_discard+1:end), NDH_J(n_discard+1:end), [plotColor 'o'], ...
     'DisplayName', 'Experimental');
% Model curve over full x range
plot(Phi, Qfit, [plotColor '-'], 'LineWidth', 2, 'DisplayName', plotLabel);
xlabel('$X_T / M_T$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('Normalised Differential Heat (J mol^{-1})', 'FontSize', 14);
legend('Location', 'east', 'FontSize', 10);
set(gca, 'FontSize', 12);

fig2 = figure;
fig2.Units    = 'inches';
fig2.Position = [6 1 4.5 3];
hold on;
if n_discard > 0
    plot(Phi(1:n_discard), residual(1:n_discard), 'o', ...
         'Color', [0.6 0.6 0.6], 'MarkerSize', 5);
end
plot(Phi(n_discard+1:end), residual(n_discard+1:end), [plotColor 'o-'], 'LineWidth', 1);
yline(0, 'k--');
xlabel('$X_T / M_T$', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Residual (J mol^{-1})', 'FontSize', 12);
set(gca, 'FontSize', 11);


%% =======================================================================
%  LOCAL MODEL FUNCTIONS
%% =======================================================================

%% ---- MNIS n=1 --------------------------------------------------------
function Q = mnis1_model(p, xdata)
% Wiseman et al. (1989) single-site isotherm.
% p = [dHb (J/mol), Kb (M^-1), n_stoich]
    L   = xdata{1};  M = xdata{2};
    dHb = p(1);  Kb = p(2);  n_st = p(3);
    r   = L ./ (n_st .* M);
    s   = 1  ./ (n_st .* Kb .* M);
    disc = max((1 + r + s).^2 - 4.*r, eps);
    Q    = 0.5 .* dHb .* (1 + (1 - r - s) ./ sqrt(disc));
end

%% ---- MNIS n=2 --------------------------------------------------------
function Q = mnis2_model(p, xdata)
% Two independent non-identical site classes.
% p = [log10(KA), dHA, log10(KB), dHB, N]
    L  = xdata{1};  M = xdata{2};
    KA = 10^p(1);  dHA = p(2);
    KB = 10^p(3);  dHB = p(4);
    N  = p(5);
    rA = L./(N.*M);  sA = 1./(N.*KA.*M);
    dA = max((1+rA+sA).^2 - 4.*rA, eps);
    QA = 0.5.*dHA.*(1 + (1-rA-sA)./sqrt(dA));
    rB = L./(N.*M);  sB = 1./(N.*KB.*M);
    dB = max((1+rB+sB).^2 - 4.*rB, eps);
    QB = 0.5.*dHB.*(1 + (1-rB-sB)./sqrt(dB));
    Q  = (KA.*QA + KB.*QB) ./ (KA + KB);
end

%% ---- DBM n=1 ---------------------------------------------------------
function dH_calc = dbm_n1_model(p, xdata)
% p = [log10(beta1), dH1, N, dH_dil]
% f_active removed: it is exactly redundant with N (both scale Mt in the
% mass balance), creating an unidentifiable ridge that traps the optimizer.
    Xt     = xdata{1};  Mt = xdata{2};
    beta   = [10^p(1)];   % 1-element array — dbm_core indexes as beta(i)
    dH_i   = [p(2)];      % 1-element array — dbm_core indexes as dH_i(i)
    N      = p(3);
    dH_dil = p(4);
    dH_calc = dbm_core(Xt, Mt, 1, beta, dH_i, N, dH_dil);
end

%% ---- DBM n=2 ---------------------------------------------------------
function dH_calc = dbm_n2_model(p, xdata)
% p = [log10(beta1), log10(beta2), dH1, dH2, N, dH_dil]
    Xt = xdata{1};  Mt = xdata{2};
    beta   = [10^p(1), 10^p(2)];
    dH_i   = [p(3), p(4)];
    N      = p(5);
    dH_dil = p(6);
    dH_calc = dbm_core(Xt, Mt, 2, beta, dH_i, N, dH_dil);
end

%% ---- DBM core --------------------------------------------------------
function dH_calc = dbm_core(Xt, Mt, n, beta, dH_i, N, dH_dil)
    np = length(Xt);
    dH_calc = zeros(np, 1);
    for k = 1:np
        X = solve_for_X(Xt(k), Mt(k), N, beta, n);
        [~, Nbar, BX, alpha_i] = dbm_partition(X, n, beta);
        S = 0;
        for i = 1:n
            S = S + dH_i(i) * alpha_i(i) * (i - Nbar);
        end
        num = N * Mt(k) * S + N * dH_dil * X;
        den = X + N * Mt(k) * BX;
        if den == 0
            dH_calc(k) = 0;
        else
            dH_calc(k) = num / den;
        end
    end
end

%% ---- DBM partition function ------------------------------------------
function [PM, Nbar, BX, alpha_i] = dbm_partition(X, n, beta)
    PM_s = 1;  Nbar_n = 0;  BX_n = 0;  a_n = zeros(1, n);
    for i = 1:n
        t      = beta(i) * X^i;
        PM_s   = PM_s   + t;
        Nbar_n = Nbar_n + i * t;
        BX_n   = BX_n   + i^2 * t;
        a_n(i) = t;
    end
    PM      = PM_s;
    Nbar    = Nbar_n / PM;
    BX      = BX_n / PM - Nbar^2;
    alpha_i = a_n / PM;
end

%% ---- DBM free-ligand solver ------------------------------------------
function X = solve_for_X(X_T, M_T, N, beta, n)
% Solve Xt = X + N*Mt*Nbar(X) for free ligand X.
% Uses fsolve with a physically-motivated initial guess that is correct
% in both the tight-binding limit (X ≈ max(0, Xt-N*Mt)) and the
% weak-binding limit (X ≈ Xt).
    if X_T <= 0
        X = 1e-20; return;
    end
    Nbar_max = n;  % Nbar saturates at n for large X
    % Tight-binding estimate: X ≈ Xt - N*Mt*n  (all sites filled)
    X_tight = max(X_T - N * M_T * Nbar_max, X_T * 1e-6);
    % Weak-binding estimate: X ≈ Xt  (negligible binding)
    X_weak  = X_T * 0.99;
    % Choose the geometric mean as starting point
    X0 = sqrt(X_tight * X_weak);
    X0 = max(min(X0, X_T * 0.9999), X_T * 1e-10);
    f = @(Xc) X_T - Xc - N * M_T * dbm_nbar(Xc, beta, n);
    opts_fs = optimset('Display', 'off', 'TolFun', 1e-14, 'TolX', 1e-14);
    [X, ~, flag] = fsolve(f, X0, opts_fs);
    if X < 0 || ~isfinite(X) || flag <= 0
        % Fallback: bisection between X_tight and X_T
        try
            fa = f(max(X_tight*0.1, 1e-20));  fb = f(X_T * 0.9999);
            if fa * fb < 0
                lo = max(X_tight*0.1, 1e-20); hi = X_T * 0.9999;
                for biter_ = 1:60
                    mid = 0.5*(lo+hi);
                    if f(lo)*f(mid) <= 0, hi = mid; else, lo = mid; end
                    if (hi-lo) < 1e-15*X_T, break; end
                end
                X = 0.5*(lo+hi);
            else
                X = X0;
            end
        catch
            X = X0;
        end
    end
    X = max(X, 1e-20);
end

function nb = dbm_nbar(X, beta, n)
    num = 0;  den = 1;
    for i = 1:n
        t = beta(i) * X^i;
        num = num + i * t;
        den = den + t;
    end
    nb = num / den;
end

%% ---- Satake-Yang theta (vectorised) ----------------------------------
function th = sy_theta_vec(Cf, Ku, u)
% Authentic Satake & Yang (1976) Biopolymers Eq. 3, vectorised over Cf.
%
%   theta = 0.5*{ 1 + [Ku*Cf*(u-1) - 1] /
%                     sqrt([Ku*Cf*(u-1) - 1]^2 + 4*u*Ku*Cf) }
%
% Physical meaning of parameters:
%   Ku : intrinsic (non-cooperative) binding constant per site (M^-1)
%   u  : nearest-neighbour cooperativity factor (u>1: cooperative)
%   Ka = Ku*u : effective cooperative binding constant; the transition
%               midpoint lies at c ≈ 1/Ka for large u.
%
% NOTE: at u=1 this does NOT give the Langmuir isotherm — that is
% expected from 1D lattice statistics (Satake & Yang 1976 Sec. III).
    Cf   = max(Cf(:), 1e-30);
    x    = Ku .* Cf .* (u - 1) - 1;
    disc = max(x.^2 + 4 .* u .* Ku .* Cf, 1e-300);
    th   = 0.5 .* (1 + x ./ sqrt(disc));
    th   = min(max(th, 0), 1);
end

%% ---- Newton solver: 2-state mass balance ----------------------------
function Cf = solve_Cf_SY2(CL, CM, Ku, u, f)
% Solves  CL = Cf + CM*f*theta(Ku,u,Cf)  by Newton-Raphson (40 iters).
% Vectorised over all injection points simultaneously.
% Initial guess: small fraction of CL (better for tight-binding regime).
    CL = CL(:);  CM = CM(:);
    % Start well below CL so the solver approaches from the bound side
    Cf = max(CL ./ (1 + Ku.*CM.*f), 1e-15);
    for iter = 1:40
        Cf = max(Cf, 1e-15);
        x    = Ku .* Cf .* (u-1) - 1;
        disc = max(x.^2 + 4.*u.*Ku.*Cf, 1e-300);
        sd   = sqrt(disc);
        th   = min(max(0.5.*(1 + x./sd), 0), 1);
        % Analytical derivative d(theta)/d(Cf)
        dddc = 2.*x.*Ku.*(u-1) + 4.*u.*Ku;
        dth  = 0.5 .* (Ku.*(u-1)./sd - x.*dddc./(2.*disc.^1.5));
        F    = Cf + CM.*f.*th - CL;
        dF   = 1  + CM.*f.*dth;
        step = F ./ max(abs(dF), 1e-30);
        Cf   = Cf - step;
        Cf   = max(min(Cf, CL), 1e-15);
        if max(abs(step)) < 1e-13 * max(CL), break; end
    end
    Cf = max(Cf, 1e-15);
end

%% ---- Newton solver: 3-state mass balance ----------------------------
function Cf = solve_Cf_SY3(CL, CM, K1, u1, f1, K2, u2, f2)
% Solves  CL = Cf + CM*(f1*theta1 + f2*theta2)  by Newton-Raphson (40 iters).
% Initial guess accounts for approximate total binding.
    CL = CL(:);  CM = CM(:);
    Cf = max(CL ./ (1 + (K1.*u1.*f1 + K2.*u2.*f2).*CM), 1e-15);
    for iter = 1:40
        Cf = max(Cf, 1e-15);
        x1   = K1.*Cf.*(u1-1) - 1;
        d1   = max(x1.^2 + 4.*u1.*K1.*Cf, 1e-300);
        th1  = min(max(0.5.*(1 + x1./sqrt(d1)), 0), 1);
        x2   = K2.*Cf.*(u2-1) - 1;
        d2   = max(x2.^2 + 4.*u2.*K2.*Cf, 1e-300);
        th2  = min(max(0.5.*(1 + x2./sqrt(d2)), 0), 1);
        dd1  = 2.*x1.*K1.*(u1-1) + 4.*u1.*K1;
        dth1 = 0.5.*(K1.*(u1-1)./sqrt(d1) - x1.*dd1./(2.*d1.^1.5));
        dd2  = 2.*x2.*K2.*(u2-1) + 4.*u2.*K2;
        dth2 = 0.5.*(K2.*(u2-1)./sqrt(d2) - x2.*dd2./(2.*d2.^1.5));
        F    = Cf + CM.*(f1.*th1 + f2.*th2) - CL;
        dF   = 1  + CM.*(f1.*dth1 + f2.*dth2);
        step = F ./ max(abs(dF), 1e-30);
        Cf   = Cf - step;
        Cf   = max(min(Cf, CL), 1e-15);
        if max(abs(step)) < 1e-13 * max(CL), break; end
    end
    Cf = max(Cf, 1e-15);
end

%% ---- SY 2-state ITC differential heat model --------------------------
function Q = sy2_itc(P, Xt, Mt)
% ITC normalised differential heat for the Satake-Yang 2-state model.
%
% Physical model (per mole of injectant):
%   NDH = (dHb - dH_dil) * Mt * f * d(theta)/d(Xt)  +  dH_dil
%
% where d(theta)/d(Xt) is obtained by differentiating the mass balance
%   Xt = Cf + Mt*f*theta(Ku, u, Cf)
% with respect to Xt via the chain rule:
%   dCf/dXt      = 1 / (1 + Mt*f * dtheta/dCf)
%   dtheta/dXt   = (dtheta/dCf) * dCf/dXt
%
% P = [Ku (M^-1), u, dHb (J/mol), dH_dil (J/mol)]
%   Ku    : intrinsic binding constant per lattice site
%   u     : nearest-neighbour cooperativity (u>1: cooperative)
%   dHb   : molar binding enthalpy (theta->0 limit, early plateau)
%   dH_dil: injection baseline / dilution heat (theta->1 limit, late plateau)
    Ku = P(1);  u = P(2);  dHb = P(3);  dH_dil = P(4);
    f  = 1.0;   % stoichiometry fixed at 1 for 2-state; extend via f parameter if needed

    Cf = solve_Cf_SY2(Xt, Mt, Ku, u, f);

    % d(theta)/d(Cf) analytically from SY isotherm
    x    = Ku .* Cf .* (u - 1) - 1;
    disc = max(x.^2 + 4.*u.*Ku.*Cf, 1e-300);
    sd   = sqrt(disc);
    dddc = 2.*x.*Ku.*(u-1) + 4.*u.*Ku;          % d(disc)/d(Cf)
    dth_dCf = 0.5 .* (Ku.*(u-1)./sd - x.*dddc ./ (2.*disc.^1.5));

    % Chain rule: d(theta)/d(Xt)
    dth_dXt = dth_dCf ./ max(1 + Mt.*f.*dth_dCf, 1e-30);

    Q = (dHb - dH_dil) .* Mt .* f .* dth_dXt  +  dH_dil;
end

%% ---- SY 3-state ITC differential heat model --------------------------
function Q = sy3_itc(P, Xt, Mt)
% ITC normalised differential heat for the Satake-Yang 3-state model.
%
% Two independent cooperative transitions share the same free-ligand Cf.
% Each transition j has its own intrinsic constant Kj, cooperativity uj,
% stoichiometry fj, and binding enthalpy dHbj.
%
%   theta_j(Cf) = SY(Kj, uj, Cf)
%   bound_j     = Mt * fj * theta_j
%   Total bound = Mt*(f1*theta1 + f2*theta2)
%   Mass balance: Xt = Cf + Mt*(f1*theta1 + f2*theta2)
%
% NDH = sum_j [ (dHbj - dH_dil) * Mt*fj * d(theta_j)/d(Xt) ]  +  dH_dil
%
% where d(theta_j)/d(Xt) = (dtheta_j/dCf) / (1 + Mt*sum_k[fk*dtheta_k/dCf])
%
% P = [K1, u1, f1,  K2, u2, f2,  dHb1, dHb2, dH_dil]
    K1=P(1); u1=P(2); f1=P(3);
    K2=P(4); u2=P(5); f2=P(6);
    dHb1=P(7); dHb2=P(8); dH_dil=P(9);

    Cf = solve_Cf_SY3(Xt, Mt, K1, u1, f1, K2, u2, f2);

    % d(theta_j)/d(Cf) for each transition
    [dth1_dCf] = sy_dtheta_dCf(Cf, K1, u1);
    [dth2_dCf] = sy_dtheta_dCf(Cf, K2, u2);

    % Common denominator: 1 + Mt*(f1*dth1/dCf + f2*dth2/dCf)
    denom = max(1 + Mt.*(f1.*dth1_dCf + f2.*dth2_dCf), 1e-30);

    dth1_dXt = dth1_dCf ./ denom;
    dth2_dXt = dth2_dCf ./ denom;

    Q = (dHb1 - dH_dil).*Mt.*f1.*dth1_dXt ...
      + (dHb2 - dH_dil).*Mt.*f2.*dth2_dXt ...
      + dH_dil;
end

%% ---- Analytical d(theta)/d(Cf) for one SY transition -----------------
function dth = sy_dtheta_dCf(Cf, Ku, u)
% Returns d(theta)/d(Cf) evaluated at Cf for the SY isotherm.
    Cf   = max(Cf(:), 1e-30);
    x    = Ku .* Cf .* (u - 1) - 1;
    disc = max(x.^2 + 4.*u.*Ku.*Cf, 1e-300);
    sd   = sqrt(disc);
    dddc = 2.*x.*Ku.*(u-1) + 4.*u.*Ku;
    dth  = 0.5 .* (Ku.*(u-1)./sd - x.*dddc ./ (2.*disc.^1.5));
end

%% ---- 3-point smoothing helper ----------------------------------------
function y = smooth3pt(y)
    N = length(y);
    for i = 2:N-1
        y(i) = (y(i-1) + y(i) + y(i+1)) / 3;
    end
end