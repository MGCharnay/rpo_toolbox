% =========================================================================
% RPO Analysis & Formula Prototyping Driver
% Workflow:
%   - Run the whole file (F5) ONCE per MATLAB session or new case study.
%   - Then edit ONLY Section 4 and press Ctrl+Enter (Run Section) for
%     instant (< 20 ms) iteration across formulas, weights, and thresholds.
% =========================================================================

%% 0. 4-Archetype Case-Study Selector & Switches
if ~exist('BATCH_MODE', 'var') || ~BATCH_MODE
    BATCH_MODE    = false;
    active_case   = "athena_luch";
    case_registry = get_case_registry();
    cdef          = case_registry.(active_case);

    RUN_STAGE1                = false; % Set true to force-regenerate obs_file from CSVs
    RUN_STAGE1_AUDIT          = false; % Set true to print CDM trigger & noise diagnostics
    REBUILD_MC                = false; % Set true to force-rebuild Monte Carlo ensemble
    RUN_MC_SANDBOX            = true;  % Section 4A: taxonomy-grouped 1-line formulas + 95% CIs
    RUN_PROTOTYPE_SCORER      = true;  % Section 4B: vectorized Safety + clustered Hostility audit
    RUN_SENSITIVITY_SWEEP     = true;  % Section 4C: discrete Stage 2B threshold-sensitivity bands
    RUN_COORBITAL_PERSISTENCE = true;  % Section 4D: symmetric Co-Orbital Persistence index (GEO primary)
    RUN_BENCHMARK_BATCH       = false; % Set true to compare all 4 archetypes under frozen Stage 2 cfg
end

case_tag   = string(cdef.case_tag);
target_csv = char(cdef.target_csv);
chaser_csv = char(cdef.chaser_csv);
obs_file   = char(cdef.obs_file);
t0         = cdef.t0;
t1         = cdef.t1;
dt_step    = cdef.dt_step;

%% 1. Stage 1 — Generate & Save Pure Observables (Run ONCE per case study)
if RUN_STAGE1 || ~isfile(obs_file)
    opts = struct( ...
        'include_j2', true, ...
        'verbose',    true, ...
        'toolbox_opts', struct( ...
            'warn_on_maneuver',     false, ...
            'use_cfar_thresh',      true, ...
            'cdm_false_alarm_rate', 1e-3, ...
            'cdm_dv_thresh',        [], ...
            'include_j2_stm',       true, ...
            'kinematic_blend_vel',  true, ...
            'burn_intersect_sigma', 3.0));

    obs = extract_rpo_observables(target_csv, chaser_csv, t0, t1, dt_step, opts);
    obs.meta.stage1_opts = opts;
    obs.meta.case_tag    = case_tag;
    obs_dir = fileparts(obs_file);
    if ~isempty(obs_dir) && ~isfolder(obs_dir), mkdir(obs_dir); end
    save(obs_file, 'obs');
    clear mc cf_cache sens_gap_caches pers_cache % Prevents stale Stage 2 caches after fresh Stage 1
    print_stage1_summary(obs);
end

%% 2. Load Frozen Stage 1 Data & Optional Diagnostic Audit
needs_load = ~exist('obs', 'var') || ~isfield(obs.meta, 'case_tag') || ...
    ~strcmp(string(obs.meta.case_tag), case_tag);
if needs_load
    S   = load(obs_file, 'obs');
    obs = S.obs;
    obs.meta.case_tag = case_tag;
    clear mc cf_cache sens_gap_caches pers_cache % Prevent stale caches if switching case studies
end

if RUN_STAGE1_AUDIT
    print_stage1_summary(obs);
    run_cdm_audit(obs);
end

%% 3. Build In-Memory Caches ONCE per Session (MC Ensemble + Self-Validating CF Cache)
if REBUILD_MC || ~exist('mc', 'var')
    fprintf('Building 1,000-run correlated Monte Carlo ensemble in RAM...\n');
    mc_opts = struct( ...
        'n_mc',               1000, ...
        'seed',               42, ...
        'exclude_unobserved', true, ...
        'oscillate_rc',       true, ...
        'store_ric',          true);
    mc = generate_rpo_mc_ensemble(obs, mc_opts);
end

if RUN_PROTOTYPE_SCORER && ~exist('cf_cache', 'var')
    fprintf('Caching Stage 2 clustered counterfactuals in RAM...\n');
    res_base = score_rpo_prototype(obs);
    cf_cache = res_base.shadowing.cf_cache;
end

%% 4. RAPID ITERATION SANDBOX — Edit Here & Press Ctrl+Enter (< 20 ms)

% Guard optional workspace caches against Ctrl+Enter after partial F5 runs
if ~exist('cf_cache',        'var'), cf_cache        = [];       end
if ~exist('mc',              'var'), mc              = [];       end
if ~exist('sens_gap_caches', 'var'), sens_gap_caches = struct(); end
if ~exist('BATCH_MODE',      'var'), BATCH_MODE      = false;    end
if ~exist('extra_scores',    'var'), extra_scores    = struct(); end

% Shared symmetric regime scales (identical source of truth across Stage 2 scorers)
a_med_m       = mean([median(obs.s_tgt.a, 'omitnan'), median(obs.s_chs.a, 'omitnan')], 'omitnan');
reg_def       = get_regime_defaults(a_med_m);
R_slot_km     = reg_def.R_slot_m / 1e3;
R_prox_km     = reg_def.R_prox_m / 1e3;
R_safe_m      = reg_def.R_safe_scale_m;
W_roll_days   = reg_def.W_roll_days;
W_roll_hr     = W_roll_days * 24.0;
sigma_soft_km = reg_def.sigma_soft_km;
R_prox_eff_km = hypot(R_prox_km, sigma_soft_km);
mc_meta       = struct( ...
    'regime',      string(reg_def.regime), ...
    'R_slot_km',   R_slot_km, ...
    'R_prox_km',   R_prox_km, ...
    'W_roll_days', W_roll_days);

% --- 4A. Stage 2A Taxonomy-Grouped Observables With 95% CIs ---
if RUN_MC_SANDBOX && ~isempty(mc)
    m          = mc.valid_mask;
    dt_hr_full = mc.dt_hr(:).';
    dt_hr      = dt_hr_full(m).';
    T_conf_hr  = sum(dt_hr);

    danger_formulas = {
        'Min confirmed range [km]', ...
        @(s) min(s.range(:, m), [], 2) / 1e3;

        'Closing hazard: P99(closing / r^2) [1/(km*hr)]', ...
        @(s) quantile_rows(3.6 * max(0, -s.range_rate(:, m)) ./ ((s.range(:, m) / 1e3).^2), 0.99);

        'Closing hazard: P99((closing/r)*exp(-r/R_safe)) [1/hr]', ...
        @(s) 3600 * quantile_rows((max(0, -s.range_rate(:, m)) ./ s.range(:, m)) .* ...
             exp(-s.range(:, m) ./ R_safe_m), 0.99);
    };

    presence_formulas = {
        'Dwell fraction < R_slot [-]', ...
        @(s) (double(s.range(:, m) <= R_slot_km * 1e3) * dt_hr) ./ T_conf_hr;

        'Dwell fraction < R_prox [-]', ...
        @(s) (double(s.range(:, m) <= R_prox_km * 1e3) * dt_hr) ./ T_conf_hr;

        'Peak rolling dwell < R_slot [hr]', ...
        @(s) max_rolling_integral(double(s.range(:, m) <= R_slot_km * 1e3), m, dt_hr_full, W_roll_hr);

        'Peak rolling dwell < R_prox [hr]', ...
        @(s) max_rolling_integral(double(s.range(:, m) <= R_prox_km * 1e3), m, dt_hr_full, W_roll_hr);

        'Mean softened proximity intensity [r<R_prox, 1/km]', ...
        @(s) (((1 ./ hypot(s.range(:, m)/1e3, sigma_soft_km)) .* (s.range(:, m) <= R_prox_km * 1e3)) * dt_hr) ./ T_conf_hr;

        'Peak rolling softened int(1/r) dt [r<R_prox, hr/km]', ...
        @(s) max_rolling_integral((1 ./ hypot(s.range(:, m)/1e3, sigma_soft_km)) .* (s.range(:, m) <= R_prox_km * 1e3), m, dt_hr_full, W_roll_hr);

        'Mean softened hinge intensity [1/km]', ...
        @(s) (max(0, (1 ./ hypot(s.range(:, m)/1e3, sigma_soft_km)) - (1 / R_prox_eff_km)) * dt_hr) ./ T_conf_hr;

        'Peak rolling softened hinge dt [hr/km]', ...
        @(s) max_rolling_integral(max(0, (1 ./ hypot(s.range(:, m)/1e3, sigma_soft_km)) - (1 / R_prox_eff_km)), m, dt_hr_full, W_roll_hr);

        'Mean softened harmonic distance [r<R_prox, km]', ...
        @(s) (double(s.range(:, m) <= R_prox_km * 1e3) * dt_hr) ./ ...
             (((1 ./ hypot(s.range(:, m)/1e3, sigma_soft_km)) .* (s.range(:, m) <= R_prox_km * 1e3)) * dt_hr);
    };

    groups = {'DANGEROUSNESS OBSERVABLES', danger_formulas; ...
              'HOSTILITY / PERSISTENT-PRESENCE OBSERVABLES', presence_formulas};
    mc_results = {};
    for g = 1:size(groups, 1)
        fprintf('\n=== %s (%s) ===\n', groups{g, 1}, case_tag);
        fprintf('%-55s | %9s | %21s | %7s | %6s\n', 'Formula', 'Det', '95% CI', 'CI +/-%', 'P(val)');
        fprintf('%s\n', repmat('-', 1, 110));
        fg = groups{g, 2};
        for i = 1:size(fg, 1)
            r = eval_rpo_metric(mc, fg{i, 2}, fg{i, 1});
            mc_results{end+1, 1} = r; %#ok<SAGROW>
            if ~isfinite(r.rel_ci_half_pct)
                rel_str = '    N/A';
            else
                rel_str = sprintf('%6.1f%%', r.rel_ci_half_pct);
            end
            fprintf('%-55s | %9.4g | [%9.4g, %9.4g] | %7s | %5.1f%%\n', ...
                r.name, r.det, r.ci95(1), r.ci95(2), rel_str, 100 * r.valid_draw_frac);
        end
    end
elseif RUN_MC_SANDBOX
    fprintf('[Section 4A] mc not in workspace — press F5 once to build.\n');
end

% --- 4B. Stage 2B Prototype Scorer (Regime-Invariant Policy Knobs) ---
% Physical scales (R_slot_m, R_prox_m, R_safe_scale_m) are omitted here so
% score_rpo_prototype infers exact GEO/MEO/LEO defaults per case.
cfg_base = struct( ...
    'w_reactive',           1.5, ...
    'w_approach',           1.5, ...
    'w_sustainment',        1.0, ...
    'k_sigma',              2.5, ...
    'require_same_da_sign', false);

if RUN_PROTOTYPE_SCORER
    cfg_run                 = cfg_base;
    cfg_run.cf_events_cache = cf_cache;
    res      = score_rpo_prototype(obs, cfg_run, [], mc);
    cf_cache = res.shadowing.cf_cache; % Persist refreshed self-validating cache
    if ~BATCH_MODE
        print_stage2_summary(res);
        disp(res.shadowing.audit_table);
    end
end

% --- 4C. Discrete Stage 2B Sensitivity Sweep (Cached, < 20 ms on Ctrl+Enter) ---
if RUN_SENSITIVITY_SWEEP && RUN_PROTOTYPE_SCORER
    [sens_tbl, sens_gap_caches] = run_stage2_sensitivity_sweep(obs, cfg_base, res, sens_gap_caches);
end

% --- 4D. Symmetric Co-Orbital Persistence Index (Primary Index 2 in GEO) ---
if ~exist('RUN_COORBITAL_PERSISTENCE', 'var'), RUN_COORBITAL_PERSISTENCE = true; end
if ~exist('pers_cache',                'var'), pers_cache                = [];   end
if RUN_COORBITAL_PERSISTENCE
    cfg_pers = struct( ...
        'w_prox',  0.40, ...
        'w_slot',  0.30, ...
        'w_close', 0.30); % Omit R_slot_m, R_prox_m, W_roll_days for multi-regime safety
    res_pers   = score_coorbital_persistence(obs, cfg_pers, mc);
    pers_cache = res_pers.cache;
    extra_scores.coorbital_persistence = res_pers; % Auto-archived to results/batch_full_results.mat
    if ~BATCH_MODE
        print_persistence_summary(res_pers);
    end
end

% --- Optional 4-Archetype Calibration Batch Comparison (Multi-Regime Safe) ---
if RUN_BENCHMARK_BATCH
    batch_tbl = run_archetype_batch(case_registry, cfg_base);
end

%% ================= LOCAL HELPERS (MUST STAY AT BOTTOM) =================
function print_stage1_summary(obs)
    n_tgt_b = 0; n_tgt_m = 0;
    if ~isempty(obs.s_tgt.cdm)
        fl = [obs.s_tgt.cdm.maneuver_detected];
        n_tgt_b = sum(fl);
        n_tgt_m = sum(fl & ~[obs.s_tgt.cdm.orbits_intersect]);
    end
    n_chs_b = 0; n_chs_m = 0;
    if ~isempty(obs.s_chs.cdm)
        fl = [obs.s_chs.cdm.maneuver_detected];
        n_chs_b = sum(fl);
        n_chs_m = sum(fl & ~[obs.s_chs.cdm.orbits_intersect]);
    end

    fprintf('\n--- Stage 1 Audit (%s) ---\n', obs.meta.frame);
    fprintf('Confirmed epochs         : %d / %d (%.1f%%)\n', ...
        sum(obs.confirmed_mask), numel(obs.t_grid), 100 * mean(obs.confirmed_mask));
    fprintf('Target burns (non-int.)  : %d (%d)\n', n_tgt_b, n_tgt_m);
    fprintf('Chaser burns (non-int.)  : %d (%d)\n', n_chs_b, n_chs_m);
    fprintf('Max blend vel correction : Tgt = %.3f m/s | Chs = %.3f m/s\n', ...
        max(obs.s_tgt.blend_vel_corr_mag), max(obs.s_chs.blend_vel_corr_mag));
end

function run_cdm_audit(obs)
    for name = ["s_tgt", "s_chs"]
        c = obs.(name).cdm;
        reasons = [c.trigger_reason];
        dv      = [c.delta_v];
        da      = abs([c.da_terminal]);
        dr      = [c.dr_terminal] / 1e3;
        cfar    = [c.cfar_ratio];
        fprintf('\n=== %s (%d intervals) ===\n', name, numel(c));
        fprintf('Triggers  : cdm=%d | da_jump=%d | cdm_and_da=%d | none=%d\n', ...
            sum(reasons=="cdm"), sum(reasons=="da_jump"), sum(reasons=="cdm_and_da"), sum(reasons=="none"));
        fprintf('Median/P90: dV=%.3f / %.3f m/s | |da|=%.0f / %.0f m | dr=%.2f / %.2f km | cfar=%.1f / %.1f\n', ...
            median(dv,'omitnan'), prctile_base(dv,90), ...
            median(da,'omitnan'), prctile_base(da,90), ...
            median(dr,'omitnan'), prctile_base(dr,90), ...
            median(cfar,'omitnan'), prctile_base(cfar,90));
        q = ~obs.(name).unobserved_transfer;
        fprintf('Max quiet-only blend vel corr: %.3f m/s\n', max(obs.(name).blend_vel_corr_mag(q)));
    end
end

function v = prctile_base(x, p)
    x = sort(x(isfinite(x)));
    v = x(max(1, min(numel(x), round(p/100 * numel(x)))));
end

function q = quantile_rows(M, p)
    Ms = sort(M, 2);
    k  = max(1, min(size(M, 2), round(p * size(M, 2))));
    q  = Ms(:, k);
end

function reg = get_case_registry()
reg = struct();

% 1. Uncooperative / Adversarial Stalker (GEO)
reg.athena_luch = struct( ...
    'case_tag',   "athena_luch", ...
    'archetype',  "Adversarial GEO Stalker", ...
    'target_csv', 'ATHENA_FIDUS.csv', ...
    'chaser_csv', 'LUCH_OLYMP.csv', ...
    'obs_file',   'obs_athena_luch.mat', ...
    't0',         datetime('2017-10-24T15:19:01', 'TimeZone', 'UTC'), ...
    't1',         datetime('2018-01-12T22:48:05', 'TimeZone', 'UTC'), ...
    'dt_step',    minutes(15));

% 2. Primary Hostility Negative Control (Adjacent-Slot Commercial GEO, 0.2-0.3 deg)
reg.geo_adj_control = struct( ...
    'case_tag',   "geo_adj_control", ...
    'archetype',  "Adjacent-Slot GEO Negative Control", ...
    'target_csv', 'GEO_ADJ_TGT.csv', ...
    'chaser_csv', 'GEO_ADJ_CHS.csv', ...
    'obs_file',   'obs_geo_adj_control.mat', ...
    't0',         datetime('2017-10-24T00:00:00', 'TimeZone', 'UTC'), ...
    't1',         datetime('2018-01-12T00:00:00', 'TimeZone', 'UTC'), ...
    'dt_step',    minutes(15));

% 3. Opacity Justification Test (Co-Located Cooperative Commercial GEO, ~35 km box)
reg.geo_colocated_opacity = struct( ...
    'case_tag',   "geo_colocated_opacity", ...
    'archetype',  "Co-Located Cooperative GEO (Opacity Test)", ...
    'target_csv', 'GEO_COLOC_TGT.csv', ...
    'chaser_csv', 'GEO_COLOC_CHS.csv', ...
    'obs_file',   'obs_geo_colocated_opacity.mat', ...
    't0',         datetime('2017-10-24T00:00:00', 'TimeZone', 'UTC'), ...
    't1',         datetime('2018-01-12T00:00:00', 'TimeZone', 'UTC'), ...
    'dt_step',    minutes(15));

% 4. High-Proximity Cooperative Servicing Benchmark (MEV-1 / Intelsat-901)
reg.mev1_intelsat901 = struct( ...
    'case_tag',   "mev1_intelsat901", ...
    'archetype',  "High-Proximity Cooperative Servicing", ...
    'target_csv', 'INTELSAT_901.csv', ...
    'chaser_csv', 'MEV_1.csv', ...
    'obs_file',   'obs_mev1_intelsat901.mat', ...
    't0',         datetime('2020-02-01T00:00:00', 'TimeZone', 'UTC'), ...
    't1',         datetime('2020-03-01T00:00:00', 'TimeZone', 'UTC'), ...
    'dt_step',    minutes(15));
end

function peak_val = max_rolling_integral(X_valid, valid_mask, dt_hr_full, win_hr)
n_runs = size(X_valid, 1);
N_full = numel(valid_mask);
dt_pos = dt_hr_full(dt_hr_full > 0);
if isempty(dt_pos)
    peak_val = NaN(n_runs, 1);
    return;
end
win_steps = max(1, round(win_hr / median(dt_pos)));
X_full    = zeros(n_runs, N_full);
X_full(:, valid_mask) = X_valid;
W_full    = X_full .* dt_hr_full(:).';
if N_full <= win_steps
    peak_val = sum(W_full, 2);
else
    roll     = movsum(W_full, win_steps, 2, 'Endpoints', 'discard');
    peak_val = max(roll, [], 2);
end
end

function print_stage2_summary(res)
sf     = res.safety;
sh     = res.shadowing;
ar     = sh.shadowing_activity_rate;
has_ci = isstruct(sf) && isfield(sf, 'ci95') && isstruct(sf.ci95) && isfield(sf.ci95, 'min_range_km');

fprintf('\n================================================================================\n');
if isfield(sf, 'unconfirmed_pct')
    fprintf('STAGE 2 POLICY SUMMARY | Case: %s | Regime: %s | Confirmed: %.1f%% (%.1f d)\n', ...
        res.meta.case_tag, res.meta.regime, 100 - sf.unconfirmed_pct, sh.confirmed_days);
else
    fprintf('STAGE 2 POLICY SUMMARY | Case: %s | Regime: %s | Confirmed: %.1f d\n', ...
        res.meta.case_tag, res.meta.regime, sh.confirmed_days);
end
fprintf('================================================================================\n');

if isfield(sf, 'min_range_km')
    fprintf('[DANGEROUSNESS / SPACE SAFETY] (R_safe=%.0f km, V_crit=%.1f m/s, Pc=%s)\n', ...
        sf.R_safe_scale_m/1e3, sf.V_crit_ms, sf.pc_source);
    if has_ci
        fprintf('  Min confirmed range   : %8.2f km   [95%% CI: %7.2f, %7.2f] @ %s\n', ...
            sf.min_range_km, sf.ci95.min_range_km(1), sf.ci95.min_range_km(2), string(sf.t_min_range));
        fprintf('  Min 3D Mahalanobis    : %8.2f sig  [95%% CI: %7.2f, %7.2f]\n', ...
            sf.min_d_mahal_sigma, sf.ci95.min_d_mahal_sigma(1), sf.ci95.min_d_mahal_sigma(2));
        if sf.pc_source == "CDM"
            fprintf('  Peak Pc (CDM)         : %.3e [95%% CI: %.3e, %.3e]\n', ...
                sf.peak_pc, sf.ci95.peak_pc(1), sf.ci95.peak_pc(2));
        elseif isfield(sf, 'peak_pc_upper_bound') && isfield(sf.ci95, 'peak_pc_upper_bound')
            fprintf('  Pc upper bound (TLE)  : %.3e [95%% CI: %.3e, %.3e] (geometric ceiling)\n', ...
                sf.peak_pc_upper_bound, sf.ci95.peak_pc_upper_bound(1), sf.ci95.peak_pc_upper_bound(2));
        end
        fprintf('  Time inside 3-sigma   : %8.2f hr   [95%% CI: %7.2f, %7.2f]\n', ...
            sf.time_inside_3sigma_hr, sf.ci95.time_inside_3sigma_hr(1), sf.ci95.time_inside_3sigma_hr(2));
        fprintf('  Time inside R_safe    : %8.2f hr   [95%% CI: %7.2f, %7.2f]\n', ...
            sf.time_inside_R_safe_hr, sf.ci95.time_inside_R_safe_hr(1), sf.ci95.time_inside_R_safe_hr(2));
        fprintf('  Peak leaky exposure   : %8.3f hr   [95%% CI: %7.3f, %7.3f]\n', ...
            sf.peak_leaky_exposure_hr, sf.ci95.peak_leaky_exposure_hr(1), sf.ci95.peak_leaky_exposure_hr(2));
    else
        fprintf('  Min confirmed range   : %8.2f km @ %s\n', sf.min_range_km, string(sf.t_min_range));
        fprintf('  Min 3D Mahalanobis    : %8.2f sig\n', sf.min_d_mahal_sigma);
        if sf.pc_source == "CDM"
            fprintf('  Peak Pc (CDM)         : %.3e\n', sf.peak_pc);
        elseif isfield(sf, 'peak_pc_upper_bound')
            fprintf('  Pc upper bound (TLE)  : %.3e (geometric ceiling)\n', sf.peak_pc_upper_bound);
        end
        fprintf('  Time <3sig / <R_safe  : %.2f hr / %.2f hr | Peak exposure: %.3f hr\n', ...
            sf.time_inside_3sigma_hr, sf.time_inside_R_safe_hr, sf.peak_leaky_exposure_hr);
    end
end

fprintf('\n[HOSTILITY / COUNTERFACTUAL SHADOWING] (R_slot=%.1f km, R_prox=%.0f km)\n', ...
    sh.R_slot_m/1e3, sh.R_prox_m/1e3);
fprintf('  Raw -> Clustered eps  : Target %d -> %d (%d sig; %d causal-elig) | Chaser %d -> %d (%d nearby)\n', ...
    sh.n_tgt_raw, sh.n_tgt_episodes, sh.n_tgt_sig_episodes, sh.n_tgt_causal_elig, ...
    sh.n_chs_raw, sh.n_chs_episodes, sh.n_nearby_chs_episodes);
fprintf('  Class breakdown       : REACTIVE=%d | APPROACH=%d | SUSTAIN=%d | DEPART=%d | NEUTRAL=%d\n', ...
    sh.n_reactive, sh.n_approach, sh.n_sustainment, sh.n_departure, sh.n_neutral);
fprintf('  Activity rates (/30d) : Hostile eps=%.2f (%.2f in-prox) | Weighted pts=%.2f (%.2f in-prox)\n', ...
    ar.hostile_ep_per_30d_confirmed, ar.hostile_ep_per_30d_in_prox, ...
    ar.weighted_pts_per_30d_confirmed, ar.weighted_pts_per_30d_in_prox);
fprintf('  Hostile share         : Nearby=%.1f%% (%d/%d) | All=%4.1f%% (%d/%d)\n', ...
    100 * sh.hostile_maneuver_share, sh.n_hostile, sh.n_nearby_chs_episodes, ...
    100 * sh.hostile_share_all, sh.n_hostile, sh.n_chs_episodes);
fprintf('  Reactivity metrics    : Tgt response frac=%.1f%% (%d/%d) | Reactive eps/elig Tgt=%.2f\n', ...
    100 * sh.reactive_tgt_response_frac, sh.n_elig_tgt_responded, sh.n_tgt_causal_elig, ...
    sh.reactive_ep_per_tgt_ep);
fprintf('  Coincidence baseline  : p_coinc=%.3f | E[React]=%.2f | Excess=%.2f (%.2f/30d) | p=%.4f\n', ...
    sh.p_coinc, sh.expected_reactive, sh.excess_reactive_count, sh.excess_reactive_per_30d, sh.binom_p_value);
if isfield(sh, 'peak_roll_dwell_prox_hr') && isfield(sh, 'W_roll_hr')
    fprintf('  Confirmed dwell frac  : <R_slot=%.1f%% (%.1f hr) | <R_prox=%.1f%% (%.1f hr) | Peak %.0fd=%.1f hr\n', ...
        100 * sh.dwell_slot_frac, sh.dwell_slot_hr, ...
        100 * sh.dwell_prox_frac, sh.dwell_prox_hr, ...
        sh.W_roll_hr / 24, sh.peak_roll_dwell_prox_hr);
else
    fprintf('  Confirmed dwell frac  : <R_slot=%.1f%% (%.1f hr) | <R_prox=%.1f%% (%.1f hr)\n', ...
        100 * sh.dwell_slot_frac, sh.dwell_slot_hr, ...
        100 * sh.dwell_prox_frac, sh.dwell_prox_hr);
end
fprintf('  Policy flags          : SustainedPresence=%d | ActiveMaintenance=%d | ElevatedReactivity=%d\n', ...
    sh.flag_sustained_presence, sh.flag_active_maintenance, sh.flag_elevated_reactivity);
fprintf('================================================================================\n');
end

function [sens_tbl, sens_gap_caches] = run_stage2_sensitivity_sweep(obs, cfg_base, res_nom, sens_gap_caches)
if nargin < 4 || isempty(sens_gap_caches) || ~isstruct(sens_gap_caches)
    sens_gap_caches = struct();
end

reg_def    = get_regime_defaults([], res_nom.meta.regime);
gap_grid   = reg_def.gap_grid_hr;
react_grid = reg_def.react_grid_hr;

if isfield(cfg_base, 'min_close_gain_m') && ~isempty(cfg_base.min_close_gain_m)
    base_gain = cfg_base.min_close_gain_m;
else
    base_gain = reg_def.min_close_gain_m;
end
if isfield(cfg_base, 'tgt_min_da_m') && ~isempty(cfg_base.tgt_min_da_m)
    base_da = cfg_base.tgt_min_da_m;
else
    base_da = reg_def.tgt_min_da_m;
end

gain_grid = [0.5, 1.0, 1.5] * base_gain;
da_grid   = unique([base_da, 0.0], 'stable');

n_runs    = numel(gap_grid) * numel(react_grid) * numel(gain_grid) * numel(da_grid);
rows      = zeros(n_runs, 10);
idx       = 0;
nom_cache = res_nom.shadowing.cf_cache;

% Reuse persisted self-validating cache per distinct cluster_gap_hr
for ig = 1:numel(gap_grid)
    gap_hr = gap_grid(ig);
    fkey   = sprintf('g_%05d', round(gap_hr * 100));

    if abs(nom_cache.cache_key.cluster_gap_hr - gap_hr) <= 1e-12
        gap_cache = nom_cache;
        sens_gap_caches.(fkey) = gap_cache;
    else
        c_init = cfg_base;
        c_init.cluster_gap_hr = gap_hr;
        c_init.skip_safety    = true;
        if isfield(sens_gap_caches, fkey)
            c_init.cf_events_cache = sens_gap_caches.(fkey);
        else
            c_init.cf_events_cache = [];
        end
        r_gap     = score_rpo_prototype(obs, c_init);
        gap_cache = r_gap.shadowing.cf_cache;
        sens_gap_caches.(fkey) = gap_cache;
    end

    for ir = 1:numel(react_grid)
        for im = 1:numel(gain_grid)
            for id = 1:numel(da_grid)
                idx = idx + 1;
                c = cfg_base;
                c.cluster_gap_hr   = gap_hr;
                c.react_win_hr     = react_grid(ir);
                c.min_close_gain_m = gain_grid(im);
                c.tgt_min_da_m     = da_grid(id);
                c.cf_events_cache  = gap_cache;
                c.skip_safety      = true;

                r  = score_rpo_prototype(obs, c);
                sh = r.shadowing;
                ar = sh.shadowing_activity_rate;
                rows(idx, :) = [ ...
                    gap_hr, react_grid(ir), gain_grid(im)/1e3, da_grid(id), ...
                    sh.n_hostile, sh.n_reactive, ...
                    ar.hostile_ep_per_30d_confirmed, ar.weighted_pts_per_30d_confirmed, ...
                    sh.hostile_maneuver_share, sh.excess_reactive_per_30d];
            end
        end
    end
end

sens_tbl = array2table(rows, 'VariableNames', { ...
    'cluster_gap_hr', 'react_win_hr', 'min_close_gain_km', 'tgt_min_da_m', ...
    'n_hostile', 'n_reactive', 'hostile_ep_per_30d', 'weighted_pts_per_30d', ...
    'hostile_share', 'excess_reactive_per_30d'});

nom_sh = res_nom.shadowing;
nom_ar = nom_sh.shadowing_activity_rate;

fprintf('\n=== STAGE 2B DISCRETE SENSITIVITY BANDS (%d grid configs, %s) ===\n', n_runs, res_nom.meta.case_tag);
fprintf('  Hostile episode count    : nom = %5.1f  | range = [%5.1f, %5.1f]\n', ...
    nom_sh.n_hostile, min(sens_tbl.n_hostile), max(sens_tbl.n_hostile));
fprintf('  Reactive episode count   : nom = %5.1f  | range = [%5.1f, %5.1f]\n', ...
    nom_sh.n_reactive, min(sens_tbl.n_reactive), max(sens_tbl.n_reactive));
fprintf('  Hostile eps / 30 conf d  : nom = %5.2f  | range = [%5.2f, %5.2f]\n', ...
    nom_ar.hostile_ep_per_30d_confirmed, min(sens_tbl.hostile_ep_per_30d), max(sens_tbl.hostile_ep_per_30d));
fprintf('  Weighted pts / 30 conf d : nom = %5.2f  | range = [%5.2f, %5.2f]\n', ...
    nom_ar.weighted_pts_per_30d_confirmed, min(sens_tbl.weighted_pts_per_30d), max(sens_tbl.weighted_pts_per_30d));
fprintf('  Hostile share (nearby)   : nom = %4.1f%% | range = [%4.1f%%, %4.1f%%]\n', ...
    100*nom_sh.hostile_maneuver_share, 100*min(sens_tbl.hostile_share), 100*max(sens_tbl.hostile_share));
fprintf('  Excess reactive / 30 d   : nom = %5.2f  | range = [%5.2f, %5.2f]\n', ...
    nom_sh.excess_reactive_per_30d, min(sens_tbl.excess_reactive_per_30d), max(sens_tbl.excess_reactive_per_30d));
end

function batch_tbl = run_archetype_batch(case_registry, cfg_frozen)
names = fieldnames(case_registry);
rec   = {};
fprintf('\n=== 4-ARCHETYPE CALIBRATION BATCH (FROZEN REGIME-INVARIANT STAGE 2 PARAMS) ===\n');
for i = 1:numel(names)
    c = case_registry.(names{i});
    if ~isfile(c.obs_file)
        fprintf('  [SKIP] %-22s (%s) — missing %s\n', c.case_tag, c.archetype, c.obs_file);
        continue;
    end
    S = load(c.obs_file, 'obs');
    o = S.obs;
    o.meta.case_tag = c.case_tag;

    r  = score_rpo_prototype(o, cfg_frozen);
    sf = r.safety;
    sh = r.shadowing;
    ar = sh.shadowing_activity_rate;

    rec(end+1, :) = { ...
        string(c.case_tag), string(r.meta.regime), string(c.archetype), ...
        sf.min_range_km, sf.min_d_mahal_sigma, sf.time_inside_3sigma_hr, ...
        sh.n_nearby_chs_episodes, sh.n_hostile, sh.n_reactive, ...
        sh.hostile_maneuver_share, sh.reactive_tgt_response_frac, ...
        ar.hostile_ep_per_30d_confirmed, sh.excess_reactive_per_30d, ...
        sh.dwell_prox_frac, sh.flag_sustained_presence, ...
        sh.flag_active_maintenance, sh.flag_elevated_reactivity}; %#ok<AGROW>
end

if isempty(rec)
    batch_tbl = table();
    return;
end
batch_tbl = cell2table(rec, 'VariableNames', { ...
    'case_tag', 'regime', 'archetype', 'min_range_km', 'min_d_mahal_sig', ...
    'hr_in_3sig', 'n_nearby_ep', 'n_hostile', 'n_reactive', ...
    'hostile_share', 'tgt_resp_frac', 'hostile_ep_30d', 'excess_react_30d', ...
    'dwell_prox_frac', 'flag_pres', 'flag_maint', 'flag_react'});
disp(batch_tbl);
end

function print_persistence_summary(rp)
has_ci = isstruct(rp.ci95) && isfield(rp.ci95, 'P_sym');
fprintf('\n[CO-ORBITAL PERSISTENCE | %s | Regime: %s | Tier: %s]\n', ...
    rp.meta.case_tag, rp.meta.regime, rp.tier);
if has_ci
    fprintf('  Persistence index P_sym : %6.3f [95%% CI: %6.3f, %6.3f]\n', ...
        rp.P_sym, rp.ci95.P_sym(1), rp.ci95.P_sym(2));
    fprintf('  Peak %.0fd dwell <R_prox  : %6.1f hr (f=%.3f) [95%% CI: %5.1f, %5.1f hr]\n', ...
        rp.meta.W_roll_days, rp.peak_roll_dwell_prox_hr, rp.f_prox_roll, ...
        rp.ci95.peak_roll_dwell_prox_hr(1), rp.ci95.peak_roll_dwell_prox_hr(2));
    fprintf('  Peak %.0fd dwell <R_slot  : %6.1f hr (f=%.3f) [95%% CI: %5.1f, %5.1f hr]\n', ...
        rp.meta.W_roll_days, rp.peak_roll_dwell_slot_hr, rp.f_slot_roll, ...
        rp.ci95.peak_roll_dwell_slot_hr(1), rp.ci95.peak_roll_dwell_slot_hr(2));
    fprintf('  Rolling log-closeness   : %6.3f [95%% CI: %6.3f, %6.3f] | Soft harm dist: %.2f km\n', ...
        rp.c_roll, rp.ci95.c_roll(1), rp.ci95.c_roll(2), rp.r_harm_soft_km);
else
    fprintf('  Persistence index P_sym : %6.3f (f_prox=%.3f, f_slot=%.3f, C_roll=%.3f)\n', ...
        rp.P_sym, rp.f_prox_roll, rp.f_slot_roll, rp.c_roll);
end
fprintf('  Confirmed orbits in-zone: <R_prox=%.1f orb | <R_slot=%.1f orb | Mutual plane: %.2f deg\n', ...
    rp.dwell_prox_orbits, rp.dwell_slot_orbits, rp.mutual_plane_deg);

if isfield(rp, 'geo_slot') && isstruct(rp.geo_slot) && isfinite(rp.geo_slot.P_sym)
    gs = rp.geo_slot;
    if isstruct(gs.ci95) && isfield(gs.ci95, 'P_sym')
        fprintf('  GEO 2D Slot companion   : %6.3f [95%% CI: %6.3f, %6.3f] | Tier: %s (cap %.1f deg)\n', ...
            gs.P_sym, gs.ci95.P_sym(1), gs.ci95.P_sym(2), gs.tier, gs.max_plane_deg);
    else
        fprintf('  GEO 2D Slot companion   : %6.3f | Tier: %s (cap %.1f deg)\n', ...
            gs.P_sym, gs.tier, gs.max_plane_deg);
    end
end
end