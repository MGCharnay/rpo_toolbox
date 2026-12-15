function scores = score_rpo_prototype(obs, cfg, cdm_table, mc)
% SCORE_RPO_PROTOTYPE  Stage 2: Policy-defensible scorer for:
%   1) Space Safety / Dangerousness (vectorized over deterministic & MC, ZOH integrator)
%   2) Counterfactual Hostility / Shadowing (clustered episodes, live anisotropic CW
%      noise floors, live causal Target pairing, live signed-drift & braking-capture
%      classification, and coincidence-baseline auditing)
%
% Inputs:
%   obs       : Frozen Stage 1 struct from extract_rpo_observables
%   cfg       : Optional struct of tunable policy parameters & caches
%   cdm_table : Optional table of real CDMs [TCA_UTC, PC, MISS_DIST_M] ([] if TLE-only)
%   mc        : Optional Stage 2A Monte Carlo ensemble from generate_rpo_mc_ensemble
%               (may alternatively be supplied via cfg.mc)

    if nargin < 2 || isempty(cfg), cfg = struct(); end
    if nargin < 3, cdm_table = []; end
    if nargin < 4 || isempty(mc)
        mc = get_cfg(cfg, 'mc', []);
    end

    %% ================= 0. INFER REGIME & STAGE 1 CONTRACT =================
    a_med   = mean([median(obs.s_tgt.a, 'omitnan'), median(obs.s_chs.a, 'omitnan')], 'omitnan');
    reg_def = get_regime_defaults(a_med);
    regime  = reg_def.regime;

    include_j2 = true;
    if isfield(obs, 'meta') && isfield(obs.meta, 'stage1_opts') && ...
       isfield(obs.meta.stage1_opts, 'include_j2') && ~isempty(obs.meta.stage1_opts.include_j2)
        include_j2 = logical(obs.meta.stage1_opts.include_j2);
    end

    case_tag = "";
    if isfield(obs, 'meta') && isfield(obs.meta, 'case_tag') && ~isempty(obs.meta.case_tag)
        case_tag = string(obs.meta.case_tag);
    end

    %% ================= 1. TUNABLE STAGE 2 PARAMETERS =================
    % -- Dangerousness / Space Safety --
    skip_safety      = logical(get_cfg(cfg, 'skip_safety', false));
    R_safe_scale_m   = get_cfg(cfg, 'R_safe_scale_m',   reg_def.R_safe_scale_m);
    V_crit_ms        = get_cfg(cfg, 'V_crit_ms',        reg_def.V_crit_ms);
    hard_body_rad_m  = get_cfg(cfg, 'hard_body_rad_m',  20.0);
    sigma_r_m        = get_cfg(cfg, 'sigma_r_m',        reg_def.sigma_r_m);
    sigma_a_m        = get_cfg(cfg, 'sigma_a_m',        reg_def.sigma_a_m);
    tau_decay_hr     = get_cfg(cfg, 'tau_decay_hr',     48.0);

    % -- Clustering & Counterfactual Engine (9-field cache key parameters) --
    cf_horizon_days    = get_cfg(cfg, 'cf_horizon_days',    reg_def.cf_horizon_days);
    cluster_gap_hr     = get_cfg(cfg, 'cluster_gap_hr',     reg_def.cluster_gap_hr);
    settle_buffer_tles = max(0, round(get_cfg(cfg, 'settle_buffer_tles', 0)));
    pre_buffer_tles    = max(0, round(get_cfg(cfg, 'pre_buffer_tles',    0)));
    n_stencil          = max(32, min(48, round(get_cfg(cfg, 'n_stencil', 36))));

    % -- Hostility / Shadowing Classifier (100% live, never stale in cf_cache) --
    R_slot_m             = get_cfg(cfg, 'R_slot_m',             reg_def.R_slot_m);
    R_prox_m             = get_cfg(cfg, 'R_prox_m',             reg_def.R_prox_m);
    min_react_lag_hr     = get_cfg(cfg, 'min_react_lag_hr',     reg_def.min_react_lag_hr);
    react_win_hr         = get_cfg(cfg, 'react_win_hr',         reg_def.react_win_hr);
    min_close_gain_m     = get_cfg(cfg, 'min_close_gain_m',     reg_def.min_close_gain_m);
    min_drift_red_ms     = get_cfg(cfg, 'min_drift_red_ms',     reg_def.min_drift_red_ms);
    k_sigma              = get_cfg(cfg, 'k_sigma',              2.5);
    r_I_min_m            = get_cfg(cfg, 'r_I_min_m',            2.0 * sigma_r_m(2));
    tgt_min_da_m         = get_cfg(cfg, 'tgt_min_da_m',         reg_def.tgt_min_da_m);
    require_same_da_sign = logical(get_cfg(cfg, 'require_same_da_sign', false));

    % Episode weights
    w_approach    = get_cfg(cfg, 'w_approach',    1.5);
    w_sustainment = get_cfg(cfg, 'w_sustainment', 1.0);
    w_reactive    = get_cfg(cfg, 'w_reactive',    1.5);

    % Transparent policy flag thresholds (shared regime defaults from get_regime_defaults)
    W_roll_hr             = get_cfg(cfg, 'W_roll_days',           reg_def.W_roll_days) * 24.0;
    flag_pres_roll_frac   = get_cfg(cfg, 'pres_roll_frac',        reg_def.pres_roll_frac);
    flag_active_ep_min    = get_cfg(cfg, 'flag_active_ep_min',    reg_def.flag_active_ep_min);
    flag_active_share_min = get_cfg(cfg, 'flag_active_share_min', reg_def.flag_active_share_min);
    flag_reactive_min     = get_cfg(cfg, 'flag_reactive_min',     reg_def.flag_reactive_min);
    flag_reactive_p_max   = get_cfg(cfg, 'flag_reactive_p_max',   reg_def.flag_reactive_p_max);

    % Optional self-validating counterfactual cache
    cf_events_cache = get_cfg(cfg, 'cf_events_cache', []);

    % Shared time-grid weights & confirmed mask (hoisted above skip_safety for Section 3)
    N = numel(obs.t_grid);
    if isfield(obs, 'confirmed_mask') && ~isempty(obs.confirmed_mask)
        confirmed_mask = logical(obs.confirmed_mask(:).');
    else
        confirmed_mask = ~logical(obs.rel.unobserved_transfer(:).');
    end
    unconfirmed_pct = 100.0 * mean(~confirmed_mask);
    dt_hr_vec       = compute_trapezoidal_dt_hr(obs.t_grid);
    dt_step_vec     = hours(diff(obs.t_grid(:).'));

    %% ================= 2. DANGEROUSNESS / SPACE SAFETY (VECTORIZED) =================
    if ~skip_safety
        % Precompute 3x3xN correlated inverse covariances from Stage 1 P_rel_ric
        P_rel_ric = [];
        if isfield(obs.rel, 'P_rel_ric') && ~isempty(obs.rel.P_rel_ric)
            P_rel_ric = obs.rel.P_rel_ric;
        end
        Pinv = build_precision_matrices(P_rel_ric, N, sigma_r_m);

        safety_params = struct( ...
            'R_safe_scale_m',  R_safe_scale_m, ...
            'V_crit_ms',       V_crit_ms, ...
            'hard_body_rad_m', hard_body_rad_m, ...
            'tau_decay_hr',    tau_decay_hr, ...
            'sigma_r_m',       sigma_r_m);

        % Deterministic evaluation on obs.rel (rel_speed_ric everywhere)
        S_det = struct( ...
            'range',         obs.rel.range(:).', ...
            'rel_speed_ric', obs.rel.rel_speed_ric(:).', ...
            'range_rate',    obs.rel.range_rate(:).', ...
            'R',             obs.rel.r_ric(1, :), ...
            'I',             obs.rel.r_ric(2, :), ...
            'C',             obs.rel.r_ric(3, :));

        det_safe = eval_safety_block(S_det, confirmed_mask, Pinv, dt_hr_vec, dt_step_vec, safety_params);

        if ~isnan(det_safe.idx_min_global)
            t_min_range = obs.t_grid(det_safe.idx_min_global);
        else
            t_min_range = NaT('TimeZone', 'UTC');
        end

        peak_pc_upper_bound = det_safe.peak_pc_proxy;
        if ~isempty(cdm_table) && height(cdm_table) > 0
            peak_pc   = max(cdm_table.PC);
            pc_source = "CDM";
        else
            peak_pc   = NaN;
            pc_source = "TLE_only_no_CDM";
        end

        % Optional unified Monte Carlo uncertainty propagation (single code path)
        safety_ci95 = struct();
        if ~isempty(mc) && isstruct(mc) && isfield(mc, 'range') && size(mc.range, 2) == N
            mc_mask = confirmed_mask;
            if isfield(mc, 'valid_mask') && numel(mc.valid_mask) == N
                mc_mask = logical(mc.valid_mask(:).');
            end
            mc_dt_vec = dt_hr_vec;
            if isfield(mc, 'dt_hr') && numel(mc.dt_hr) == N
                mc_dt_vec = mc.dt_hr(:).';
            end

            mc_safe = eval_safety_block(mc, mc_mask, Pinv, mc_dt_vec, dt_step_vec, safety_params);

            safety_ci95.min_range_km           = empirical_ci95(mc_safe.min_range_km);
            safety_ci95.min_d_mahal_sigma      = empirical_ci95(mc_safe.min_d_mahal_sigma);
            safety_ci95.time_inside_3sigma_hr  = empirical_ci95(mc_safe.time_inside_3sigma_hr);
            safety_ci95.time_inside_R_safe_hr  = empirical_ci95(mc_safe.time_inside_R_safe_hr);
            safety_ci95.peak_h_inst            = empirical_ci95(mc_safe.peak_h_inst);
            safety_ci95.peak_leaky_exposure_hr = empirical_ci95(mc_safe.peak_leaky_exposure_hr);
            safety_ci95.peak_pc_upper_bound    = empirical_ci95(mc_safe.peak_pc_proxy);
            if pc_source == "CDM"
                safety_ci95.peak_pc = [peak_pc, peak_pc];
            else
                safety_ci95.peak_pc = [NaN, NaN];
            end
        end
    end

    %% ================= 3. HOSTILITY / SHADOWING CLASSIFIER =================
    t_start = obs.meta.t_start;
    t_end   = obs.meta.t_end;

    expected_key = compute_cf_cache_key( ...
        case_tag, t_start, t_end, cf_horizon_days, cluster_gap_hr, ...
        settle_buffer_tles, pre_buffer_tles, n_stencil, include_j2);

    use_cache = isstruct(cf_events_cache) && ...
                isfield(cf_events_cache, 'events') && ...
                isfield(cf_events_cache, 'tgt_episodes_all') && ...
                isfield(cf_events_cache, 'chs_episodes') && ...
                isfield(cf_events_cache, 'cache_key') && ...
                is_cache_key_match(cf_events_cache.cache_key, expected_key);

    if use_cache
        cf           = cf_events_cache.events;
        tgt_eps_all  = cf_events_cache.tgt_episodes_all;
        chs_eps      = cf_events_cache.chs_episodes;
        cf_cache_out = cf_events_cache;
    else
        if ~isempty(cf_events_cache)
            fprintf('[score_rpo_prototype] cf_cache key mismatch or outdated format — recomputing counterfactuals...\n');
        end
        clust_opts = struct( ...
            'regime',             regime, ...
            'a_med_m',            a_med, ...
            'cluster_gap_hr',     cluster_gap_hr, ...
            'settle_buffer_tles', settle_buffer_tles, ...
            'pre_buffer_tles',    pre_buffer_tles, ...
            'n_stencil',          n_stencil, ...
            'tgt_min_da_m',       tgt_min_da_m);

        % Target: cache FULL unclipped episodes so pre-t_start burns & sweeps stay exact
        tgt_eps_all = cluster_maneuver_episodes(obs.s_tgt.cdm, obs.tgt_tle_tbl, [], [], clust_opts);
        % Chaser: cluster on FULL array, then clip to [t_start, t_end] inside helper
        chs_eps     = cluster_maneuver_episodes(obs.s_chs.cdm, obs.chs_tle_tbl, t_start, t_end, clust_opts);

        cf_params = struct('include_j2', include_j2, 'n_stencil', n_stencil);
        cf = compute_counterfactuals_on_grid(obs, chs_eps, days(cf_horizon_days), cf_params);

        cf_cache_out = struct( ...
            'events',           cf, ...
            'tgt_episodes_all', tgt_eps_all, ...
            'chs_episodes',     chs_eps, ...
            'cache_key',        expected_key);
    end

    % Raw trigger counts overlapping [t_start, t_end] for diagnostic comparison
    n_tgt_raw = 0;
    if ~isempty(obs.s_tgt.cdm)
        n_tgt_raw = sum([obs.s_tgt.cdm.maneuver_detected] & ...
                        ([obs.s_tgt.cdm.t2] >= t_start) & ...
                        ([obs.s_tgt.cdm.t1] <= t_end));
    end
    n_chs_raw = 0;
    if ~isempty(obs.s_chs.cdm)
        n_chs_raw = sum([obs.s_chs.cdm.maneuver_detected] & ...
                        ([obs.s_chs.cdm.t2] >= t_start) & ...
                        ([obs.s_chs.cdm.t1] <= t_end));
    end

    % Partition Target episodes: window-overlapping counts vs. causal-eligible pool
    if isempty(tgt_eps_all)
        tgt_eps_win     = struct([]);
        elig_tgt_causal = struct([]);
        n_tgt_sig_eps   = 0;
    else
        in_win_tgt  = ([tgt_eps_all.t_ep_end] >= t_start) & ([tgt_eps_all.t_ep_start] <= t_end);
        tgt_eps_win = tgt_eps_all(in_win_tgt);

        da_all     = [tgt_eps_all.da_net_m];
        is_sig_all = isfinite(da_all) & (abs(da_all) >= tgt_min_da_m);

        if isempty(tgt_eps_win)
            n_tgt_sig_eps = 0;
        else
            da_win        = [tgt_eps_win.da_net_m];
            n_tgt_sig_eps = sum(isfinite(da_win) & (abs(da_win) >= tgt_min_da_m));
        end

        % Causal-eligible pool: significant Target burns whose reaction window has
        % strictly positive overlap with [t_start, t_end] (aligned 1-to-1 with p_coinc)
        t_rep_all   = [tgt_eps_all.t_ep_rep];
        win_a_all   = t_rep_all + hours(min_react_lag_hr);
        win_b_all   = t_rep_all + hours(react_win_hr);
        has_overlap = (min(win_b_all, t_end) > max(win_a_all, t_start));
        elig_tgt_causal = tgt_eps_all(is_sig_all & has_overlap);
    end

    n_tgt_eps         = numel(tgt_eps_win);
    n_tgt_causal_elig = numel(elig_tgt_causal);
    n_chs_eps         = numel(chs_eps);

    t_elig_rep = datetime.empty(1, 0);
    t_elig_rep.TimeZone = 'UTC';
    if n_tgt_causal_elig > 0
        t_elig_rep = [elig_tgt_causal.t_ep_rep];
    end
    tgt_responded_mask = false(1, n_tgt_causal_elig);

    % Preallocate live classification & audit vectors
    n_ev                = numel(cf);
    labels              = strings(n_ev, 1);
    event_pts           = zeros(n_ev, 1);
    sigma_cf_mean_vec   = zeros(n_ev, 1);
    sigma_cf_min_vec    = zeros(n_ev, 1);
    v_I_close_post_vec  = NaN(n_ev, 1);
    delta_v_I_close_vec = NaN(n_ev, 1);
    tgt_prior_da_vec    = NaN(n_ev, 1);
    same_da_sign_vec    = false(n_ev, 1);
    dt_since_tgt_vec    = Inf(n_ev, 1);

    n_reactive       = 0;
    n_approach       = 0;
    n_sustain        = 0;
    n_departure      = 0;
    n_neutral        = 0;
    n_nearby_chs_eps = 0;

    Sigma_ric = diag(sigma_r_m(:).^2);

    for k = 1:n_ev
        e = cf(k);

        % --- Live anisotropic CW & secular-drift noise floors ---
        drift_sig_ms    = 1.5 * e.n_tgt_rads * sigma_a_m;
        sigma_cf_mean_m = sqrt(2 * sigma_r_m(2)^2 + ...
            (drift_sig_ms^2) * (e.dt_bar_pre_s^2 + e.dt_bar_post_s^2));

        q_pre  = e.u_pre.'  * Sigma_ric * e.u_pre;
        q_post = e.u_post.' * Sigma_ric * e.u_post;
        if e.tgt_same_interval
            du = e.u_post - e.u_pre;
            sigma_static_sq = q_pre + q_post + (du.' * Sigma_ric * du);
        else
            sigma_static_sq = 2.0 * (q_pre + q_post);
        end
        sigma_cf_min_m = sqrt(sigma_static_sq + ...
            (drift_sig_ms^2) * (e.dt_pre_min_s^2 + e.dt_post_min_s^2));
        sigma_v_sec_ms = 1.5 * e.n_tgt_rads * sqrt(2) * sigma_a_m;

        sigma_cf_mean_vec(k) = sigma_cf_mean_m;
        sigma_cf_min_vec(k)  = sigma_cf_min_m;

        eff_mean_thresh  = max(min_close_gain_m, k_sigma * sigma_cf_mean_m);
        eff_min_thresh   = max(min_close_gain_m, k_sigma * sigma_cf_min_m);
        eff_drift_thresh = max(min_drift_red_ms, k_sigma * sigma_v_sec_ms);

        % --- Live post-burn signed-drift check & co-longitude deadband ---
        in_deadband = (abs(e.I_post_m) <= r_I_min_m) || ...
                      (sign(e.I_post_m) ~= sign(e.I_pre_post_m));
        if in_deadband
            v_I_close_pre_ms   = NaN;
            v_I_close_post_ms  = NaN;
            delta_v_I_close_ms = NaN;
        else
            s_ref              = -sign(e.I_post_m);
            v_I_close_pre_ms   = s_ref * e.v_I_sec_pre_ms;
            v_I_close_post_ms  = s_ref * e.v_I_sec_post_ms;
            delta_v_I_close_ms = v_I_close_post_ms - v_I_close_pre_ms;
        end
        v_I_close_post_vec(k)  = v_I_close_post_ms;
        delta_v_I_close_vec(k) = delta_v_I_close_ms;

        % Post-burn non-receding test (valid even across longitude straddles)
        not_receding_post = (abs(e.I_post_m) <= r_I_min_m) || ...
                            (-sign(e.I_post_m) * e.v_I_sec_post_ms >= -eff_drift_thresh);

        % --- Spatial gates & symmetric nearby denominator ---
        in_neighborhood      = (e.range_at_burn_m <= R_prox_m);
        min_range_gate_m     = ternary(e.cf_short_span, e.min_range_post_unclamped_m, e.min_range_post_m);
        min_range_pre_gate_m = ternary(e.cf_short_span, e.min_range_pre_unclamped_m,  e.min_range_pre_m);
        is_nearby            = (e.range_at_burn_m <= 1.5 * R_prox_m) || ...
                               (min_range_gate_m <= 1.5 * R_prox_m) || ...
                               (min_range_pre_gate_m <= 1.5 * R_prox_m);
        if is_nearby
            n_nearby_chs_eps = n_nearby_chs_eps + 1;
        end

        % --- Counterfactual intent rules (short-span vs. normal-span) ---
        if e.cf_short_span
            if in_deadband
                is_departure   = (e.delta_abs_v_sec_ms > eff_drift_thresh) && ...
                                 (abs(e.v_I_sec_post_ms) > eff_drift_thresh);
                brought_closer = false;
                sustained_prox = ~is_departure && in_neighborhood && ...
                                 (e.delta_abs_v_sec_ms < -eff_drift_thresh) && ...
                                 not_receding_post;
            else
                is_departure   = (delta_v_I_close_ms < -eff_drift_thresh) && ...
                                 (v_I_close_post_ms < 0);
                brought_closer = ~is_departure && ...
                                 (delta_v_I_close_ms > eff_drift_thresh) && ...
                                 (v_I_close_post_ms > 0);
                sustained_prox = ~is_departure && in_neighborhood && ...
                                 (e.delta_abs_v_sec_ms < -eff_drift_thresh) && ...
                                 not_receding_post;
            end
        else
            % Braking/loiter-capture guard prevents parking burns from scoring DEPARTURE
            is_braking_capture = in_neighborhood && ...
                                 (e.mean_range_post_m <= R_prox_m) && ...
                                 (e.delta_abs_v_sec_ms < -eff_drift_thresh) && ...
                                 not_receding_post;
            is_departure       = ~is_braking_capture && ...
                                 ((e.delta_mean_range_m > eff_mean_thresh) || ...
                                  (e.delta_min_range_m > eff_min_thresh && e.delta_mean_range_m > 0));
            brought_closer     = ~is_departure && ...
                                 ((e.delta_mean_range_m < -eff_mean_thresh) || ...
                                  (e.delta_min_range_m  < -eff_min_thresh));
            sustained_prox     = is_braking_capture;
        end

        % --- Live causal lookup strictly against elig_tgt_causal pool ---
        dt_since_tgt_hr = Inf;
        tgt_prior_da_m  = NaN;
        same_da_sign    = false;
        j_tgt_match     = [];
        if n_tgt_causal_elig > 0
            cand_idx = find(t_elig_rep <= (e.t_ep_rep - hours(min_react_lag_hr)));
            if ~isempty(cand_idx)
                [~, j_rel]  = max(t_elig_rep(cand_idx));
                j_tgt_match = cand_idx(j_rel);
                prior_ep    = elig_tgt_causal(j_tgt_match);
                dt_since_tgt_hr = hours(e.t_ep_rep - prior_ep.t_ep_rep);
                tgt_prior_da_m  = prior_ep.da_net_m;
                same_da_sign    = isfinite(e.chs_ep_da_m) && isfinite(tgt_prior_da_m) && ...
                                  (e.chs_ep_da_m ~= 0) && (sign(e.chs_ep_da_m) == sign(tgt_prior_da_m));
            end
        end
        dt_since_tgt_vec(k) = dt_since_tgt_hr;
        tgt_prior_da_vec(k) = tgt_prior_da_m;
        same_da_sign_vec(k) = same_da_sign;

        % --- Four-gate REACTIVE + remaining non-reactive classes ---
        gate_spatial = in_neighborhood || (min_range_gate_m <= 1.5 * R_prox_m);
        gate_hostile = ~is_departure && (brought_closer || sustained_prox);
        gate_timing  = ~isempty(j_tgt_match) && ...
                       (dt_since_tgt_hr >= min_react_lag_hr) && ...
                       (dt_since_tgt_hr <= react_win_hr);
        gate_sign    = (~require_same_da_sign) || same_da_sign;
        is_reactive  = gate_spatial && gate_hostile && gate_timing && gate_sign;

        if is_reactive
            labels(k)    = "REACTIVE";
            event_pts(k) = w_reactive;
            n_reactive   = n_reactive + 1;
            tgt_responded_mask(j_tgt_match) = true;
        elseif ~in_neighborhood && brought_closer && (min_range_gate_m <= 1.5 * R_prox_m)
            labels(k)    = "APPROACH";
            event_pts(k) = w_approach;
            n_approach   = n_approach + 1;
        elseif in_neighborhood && (sustained_prox || brought_closer)
            labels(k)    = "SUSTAINMENT";
            event_pts(k) = w_sustainment;
            n_sustain    = n_sustain + 1;
        elseif is_departure
            labels(k)    = "DEPARTURE";
            event_pts(k) = 0;
            n_departure  = n_departure + 1;
        else
            labels(k)    = "NEUTRAL";
            event_pts(k) = 0;
            n_neutral    = n_neutral + 1;
        end
    end

    % Confirmed dwell fractions inside dual physical proximity zones
    range_vec       = obs.rel.range(:).';
    confirmed_hr    = sum(dt_hr_vec(confirmed_mask));
    confirmed_days  = confirmed_hr / 24.0;
    dwell_slot_hr   = sum(dt_hr_vec(confirmed_mask & (range_vec <= R_slot_m)));
    dwell_prox_hr   = sum(dt_hr_vec(confirmed_mask & (range_vec <= R_prox_m)));
    dwell_prox_days = dwell_prox_hr / 24.0;

    % Duration-invariant peak rolling confirmed dwell inside R_prox [hr]
    [peak_roll_dwell_prox_hr, short_window_for_presence] = compute_peak_rolling_dwell_1d( ...
        obs.t_grid, confirmed_mask & isfinite(range_vec) & (range_vec <= R_prox_m), ...
        dt_hr_vec, W_roll_hr);

    if confirmed_hr > 0
        dwell_slot_frac = dwell_slot_hr / confirmed_hr;
        dwell_prox_frac = dwell_prox_hr / confirmed_hr;
    else
        dwell_slot_frac = NaN;
        dwell_prox_frac = NaN;
    end

    n_hostile            = n_reactive + n_approach + n_sustain;
    maneuver_pts         = sum(event_pts);
    n_elig_tgt_responded = sum(tgt_responded_mask);

    % Supporting coincidence baseline on exact same elig_tgt_causal pool
    coinc = compute_coincidence_baseline(elig_tgt_causal, t_start, t_end, ...
                                         min_react_lag_hr, react_win_hr, n_hostile, n_reactive);

    % Open, duration-invariant physical rates
    if confirmed_days > 0
        hostile_ep_per_30d_confirmed   = n_hostile / (confirmed_days / 30.0);
        weighted_pts_per_30d_confirmed = maneuver_pts / (confirmed_days / 30.0);
        excess_reactive_per_30d        = coinc.excess_reactive / (confirmed_days / 30.0);
    else
        hostile_ep_per_30d_confirmed   = NaN;
        weighted_pts_per_30d_confirmed = NaN;
        excess_reactive_per_30d        = NaN;
    end

    if dwell_prox_days > 0
        hostile_ep_per_30d_in_prox   = n_hostile / (dwell_prox_days / 30.0);
        weighted_pts_per_30d_in_prox = maneuver_pts / (dwell_prox_days / 30.0);
    else
        hostile_ep_per_30d_in_prox   = NaN;
        weighted_pts_per_30d_in_prox = NaN;
    end

    if n_nearby_chs_eps > 0
        hostile_maneuver_share = n_hostile / n_nearby_chs_eps;
    else
        hostile_maneuver_share = 0.0;
    end

    if n_chs_eps > 0
        hostile_share_all = n_hostile / n_chs_eps;
    else
        hostile_share_all = 0.0;
    end

    if n_tgt_causal_elig > 0
        reactive_tgt_response_frac = n_elig_tgt_responded / n_tgt_causal_elig;
        reactive_ep_per_tgt_ep     = n_reactive / n_tgt_causal_elig;
    else
        reactive_tgt_response_frac = NaN;
        reactive_ep_per_tgt_ep     = NaN;
    end

    % Transparent boolean policy flags (duration-invariant & significance-gated)
    flag_sustained_presence = isfinite(peak_roll_dwell_prox_hr) && ...
        (peak_roll_dwell_prox_hr >= flag_pres_roll_frac * W_roll_hr);

    flag_active_maintenance = flag_sustained_presence && ...
        (n_hostile >= flag_active_ep_min) && ...
        (hostile_maneuver_share >= flag_active_share_min);

    flag_elevated_reactivity = (n_reactive >= flag_reactive_min) && ...
        (coinc.excess_reactive > 0) && ...
        isfinite(coinc.binom_p_value) && ...
        (coinc.binom_p_value <= flag_reactive_p_max);

    %% ================= 4. AUDITABLE OUTPUT STRUCT =================
    scores.meta.regime           = regime;
    scores.meta.case_tag         = case_tag;
    scores.meta.cf_horizon_days  = cf_horizon_days;
    scores.meta.cluster_gap_hr   = cluster_gap_hr;
    scores.meta.include_j2       = include_j2;
    scores.meta.confirmed_days   = confirmed_days;

    % --- Dangerousness / Space Safety ---
    if skip_safety
        scores.safety = struct();
    else
        scores.safety.min_range_km           = det_safe.min_range_km;
        scores.safety.t_min_range            = t_min_range;
        scores.safety.min_d_mahal_sigma      = det_safe.min_d_mahal_sigma;
        scores.safety.peak_pc                = peak_pc;
        scores.safety.peak_pc_upper_bound    = peak_pc_upper_bound;
        scores.safety.pc_source              = pc_source;
        scores.safety.time_inside_3sigma_hr  = det_safe.time_inside_3sigma_hr;
        scores.safety.time_inside_R_safe_hr  = det_safe.time_inside_R_safe_hr;
        scores.safety.peak_h_inst            = det_safe.peak_h_inst;
        scores.safety.peak_leaky_exposure_hr = det_safe.peak_leaky_exposure_hr;
        scores.safety.unconfirmed_pct        = unconfirmed_pct;
        scores.safety.R_safe_scale_m         = R_safe_scale_m;
        scores.safety.V_crit_ms              = V_crit_ms;
        scores.safety.h_inst_ts              = det_safe.h_inst_ts;
        scores.safety.exposure_ts            = det_safe.exposure_ts;
        scores.safety.d_mahal_ts             = det_safe.d_mahal_ts;
        scores.safety.ci95                   = safety_ci95;
    end

    % --- Hostility / Shadowing (Open Physical Rates & Diagnostics) ---
    scores.shadowing.n_tgt_raw               = n_tgt_raw;
    scores.shadowing.n_chs_raw               = n_chs_raw;
    scores.shadowing.n_tgt_episodes          = n_tgt_eps;
    scores.shadowing.n_tgt_sig_episodes      = n_tgt_sig_eps;
    scores.shadowing.n_tgt_causal_elig       = n_tgt_causal_elig;
    scores.shadowing.n_elig_tgt_responded    = n_elig_tgt_responded;
    scores.shadowing.n_chs_episodes          = n_chs_eps;
    scores.shadowing.n_nearby_chs_episodes   = n_nearby_chs_eps;
    scores.shadowing.n_reactive              = n_reactive;
    scores.shadowing.n_approach              = n_approach;
    scores.shadowing.n_sustainment           = n_sustain;
    scores.shadowing.n_departure             = n_departure;
    scores.shadowing.n_neutral               = n_neutral;
    scores.shadowing.n_hostile               = n_hostile;
    scores.shadowing.maneuver_pts            = maneuver_pts;

    scores.shadowing.shadowing_activity_rate = struct( ...
        'hostile_ep_per_30d_confirmed',   hostile_ep_per_30d_confirmed, ...
        'weighted_pts_per_30d_confirmed', weighted_pts_per_30d_confirmed, ...
        'hostile_ep_per_30d_in_prox',     hostile_ep_per_30d_in_prox, ...
        'weighted_pts_per_30d_in_prox',   weighted_pts_per_30d_in_prox);

    scores.shadowing.hostile_maneuver_share     = hostile_maneuver_share;
    scores.shadowing.hostile_share_all          = hostile_share_all;
    scores.shadowing.reactive_tgt_response_frac = reactive_tgt_response_frac;
    scores.shadowing.reactive_ep_per_tgt_ep     = reactive_ep_per_tgt_ep;
    scores.shadowing.excess_reactive_count      = coinc.excess_reactive;
    scores.shadowing.excess_reactive_per_30d    = excess_reactive_per_30d;
    scores.shadowing.p_coinc                    = coinc.p_coinc;
    scores.shadowing.expected_reactive          = coinc.expected_reactive;
    scores.shadowing.binom_p_value              = coinc.binom_p_value;

    scores.shadowing.R_slot_m                   = R_slot_m;
    scores.shadowing.R_prox_m                   = R_prox_m;
    scores.shadowing.dwell_slot_hr              = dwell_slot_hr;
    scores.shadowing.dwell_prox_hr              = dwell_prox_hr;
    scores.shadowing.dwell_slot_frac            = dwell_slot_frac;
    scores.shadowing.dwell_prox_frac            = dwell_prox_frac;
    scores.shadowing.confirmed_days             = confirmed_days;
    scores.shadowing.W_roll_hr                  = W_roll_hr;
    scores.shadowing.peak_roll_dwell_prox_hr    = peak_roll_dwell_prox_hr;
    scores.shadowing.short_window_for_presence  = short_window_for_presence;

    scores.shadowing.flag_sustained_presence    = flag_sustained_presence;
    scores.shadowing.flag_active_maintenance    = flag_active_maintenance;
    scores.shadowing.flag_elevated_reactivity   = flag_elevated_reactivity;

    scores.shadowing.cf_cache                   = cf_cache_out;
    scores.shadowing.cf_events                  = cf;

    % Complete 23-column audit_table schema (live noise, signed-drift & causal cols)
    if n_ev > 0
        scores.shadowing.audit_table = table( ...
            [cf.t_ep_rep]', ...
            [cf.n_raw_intervals]', ...
            labels, ...
            event_pts, ...
            [cf.dv_sum_ms]', ...
            [cf.range_at_burn_m]' / 1e3, ...
            [cf.delta_min_range_m]' / 1e3, ...
            [cf.delta_mean_range_m]' / 1e3, ...
            [cf.mean_range_post_m]' / 1e3, ...
            sigma_cf_mean_vec / 1e3, ...
            sigma_cf_min_vec / 1e3, ...
            v_I_close_post_vec, ...
            delta_v_I_close_vec, ...
            [cf.chs_ep_da_m]', ...
            tgt_prior_da_vec, ...
            same_da_sign_vec, ...
            dt_since_tgt_vec, ...
            [cf.cf_span_hr]', ...
            [cf.cf_truncated]', ...
            [cf.cf_short_span]', ...
            [cf.min_range_post_unclamped_m]' / 1e3, ...
            [cf.delta_mean_range_unclamped_m]' / 1e3, ...
            [cf.tgt_unobs_frac]', ...
            'VariableNames', { ...
                't_ep_rep', 'n_raw_int', 'class', 'points', 'dv_sum_ms', ...
                'range_at_burn_km', 'delta_min_range_km', 'delta_mean_range_km', ...
                'mean_range_post_km', 'sigma_cf_mean_km', 'sigma_cf_min_km', ...
                'v_I_close_post_ms', 'delta_v_I_close_ms', 'chs_ep_da_m', ...
                'tgt_prior_da_m', 'same_da_sign', 'hrs_since_tgt_ep', ...
                'cf_span_hr', 'cf_truncated', 'cf_short_span', ...
                'min_range_post_unclamped_km', 'delta_mean_unclamped_km', ...
                'tgt_unobs_frac'});
    else
        scores.shadowing.audit_table = table();
    end
end

%% ================= COUNTERFACTUAL ENGINE (USES EXISTING obs.t_grid) =================
function cf_events = compute_counterfactuals_on_grid(obs, chs_eps, cf_horizon, params)
    cf_events = struct([]);
    n_eps     = numel(chs_eps);
    if n_eps == 0, return; end

    mu         = 3.986004418e14;
    include_j2 = params.include_j2;
    n_stencil  = params.n_stencil;

    if isfield(obs.s_tgt, 'r_icrf')
        r_tgt_all = obs.s_tgt.r_icrf;
        v_tgt_all = obs.s_tgt.v_icrf;
    else
        r_tgt_all = obs.s_tgt.r_teme;
        v_tgt_all = obs.s_tgt.v_teme;
    end

    t_grid   = obs.t_grid;
    t_grid_s = seconds(t_grid - t_grid(1));
    dt_grid  = t_grid(2) - t_grid(1);

    for k = 1:n_eps
        ep = chs_eps(k);

        % Clean pre-episode and post-episode Chaser TLE rows
        row_pre  = match_tle_row(obs.chs_tle_tbl, ep.t_pre_clean);
        row_post = match_tle_row(obs.chs_tle_tbl, ep.t_post_clean);

        % Stage 1 onset context directly at ep.t_ep_start (never rel_post.range(1))
        tq_s = min(max(seconds(ep.t_ep_start - t_grid(1)), t_grid_s(1)), t_grid_s(end));
        range_at_burn_m  = interp1(t_grid_s, obs.rel.range, tq_s, 'linear');
        r_curv_at_burn_m = [ ...
            interp1(t_grid_s, obs.rel.r_curv(1, :), tq_s, 'linear'); ...
            interp1(t_grid_s, obs.rel.r_curv(2, :), tq_s, 'linear'); ...
            interp1(t_grid_s, obs.rel.r_curv(3, :), tq_s, 'linear')];

        % Same-epoch 1-orbit mean SMA anchored to Target TLE valid at t_post_clean
        row_tgt_post = match_prior_tle_row(obs.tgt_tle_tbl, ep.t_post_clean);
        [a_pre_v, a_post_v, a_tgt] = compute_periodic_sma_at_epoch( ...
            row_pre, row_post, row_tgt_post, ep.t_post_clean, n_stencil, mu);

        n_tgt              = sqrt(mu / (a_tgt^3));
        T_orb_hr           = (2 * pi / n_tgt) / 3600.0;
        v_I_sec_pre_ms     = -1.5 * n_tgt * (a_pre_v  - a_tgt);
        v_I_sec_post_ms    = -1.5 * n_tgt * (a_post_v - a_tgt);
        delta_abs_v_sec_ms = abs(v_I_sec_post_ms) - abs(v_I_sec_pre_ms);

        % Hybrid horizon clamping with exact orbital-period short-span guard
        t_cf_start   = ep.t_post_clean;
        t_cf_nom_end = t_cf_start + cf_horizon;
        t_grid_end   = t_grid(end);

        if k < n_eps
            t_next_pre   = chs_eps(k+1).t_pre_clean;
            t_cf_end     = min([t_cf_nom_end, t_next_pre, t_grid_end]);
            cf_truncated = (t_next_pre < min(t_cf_nom_end, t_grid_end));
        else
            t_cf_end     = min(t_cf_nom_end, t_grid_end);
            cf_truncated = false;
        end

        idx_cf = find((t_grid >= t_cf_start) & (t_grid <= t_cf_end));
        if ~isempty(idx_cf)
            t_cf           = t_grid(idx_cf);
            r_t_cf         = r_tgt_all(:, idx_cf);
            v_t_cf         = v_tgt_all(:, idx_cf);
            tgt_unobs_frac = mean(double(obs.s_tgt.unobserved_transfer(idx_cf)));
        else
            t_cf = t_cf_start;
            [r_t_cf, v_t_cf] = propagate_tle_teme(row_tgt_post, t_cf);
            [~, idx_near]    = min(abs(t_grid - t_cf_start));
            tgt_unobs_frac   = double(obs.s_tgt.unobserved_transfer(idx_near));
        end

        cf_span_hr    = hours(t_cf(end) - t_cf(1));
        cf_short_span = (cf_span_hr < T_orb_hr);

        % Propagate pre/post Chaser TLEs on clamped window with matched IncludeJ2
        [r_pre,  v_pre]  = propagate_tle_teme(row_pre,  t_cf);
        [r_post, v_post] = propagate_tle_teme(row_post, t_cf);
        rel_pre  = teme_to_ric(r_t_cf, v_t_cf, r_pre,  v_pre,  'IncludeJ2', include_j2);
        rel_post = teme_to_ric(r_t_cf, v_t_cf, r_post, v_post, 'IncludeJ2', include_j2);

        % Along-track coordinates at post-burn onset for live Section 3 deadband test
        I_post_m     = rel_post.r_curv(2, 1);
        I_pre_post_m = rel_pre.r_curv(2, 1);

        [min_range_pre_m,  idx_min_pre]  = min(rel_pre.range);
        [min_range_post_m, idx_min_post] = min(rel_post.range);
        delta_min_range_m  = min_range_post_m - min_range_pre_m;

        mean_range_pre_m   = mean(rel_pre.range);
        mean_range_post_m  = mean(rel_post.range);
        delta_mean_range_m = mean_range_post_m - mean_range_pre_m;

        % Pure kinematic geometry & age scalars for live Section 3 CW noise floors
        dt_bar_pre_s  = mean(seconds(t_cf - ep.t_pre_clean));
        dt_bar_post_s = mean(seconds(t_cf - ep.t_post_clean));
        t_min_pre     = t_cf(idx_min_pre);
        t_min_post    = t_cf(idx_min_post);
        dt_pre_min_s  = seconds(t_min_pre  - ep.t_pre_clean);
        dt_post_min_s = seconds(t_min_post - ep.t_post_clean);

        int_pre           = sum(obs.tgt_tle_tbl.EPOCH_DT <= t_min_pre);
        int_post          = sum(obs.tgt_tle_tbl.EPOCH_DT <= t_min_post);
        tgt_same_interval = (int_pre == int_post);
        u_pre             = rel_pre.r_ric(:, idx_min_pre)   / max(min_range_pre_m,  1e-6);
        u_post            = rel_post.r_ric(:, idx_min_post) / max(min_range_post_m, 1e-6);

        % Full 3D unclamped horizon projection when truncated or short-span
        if cf_truncated || cf_short_span
            idx_in = find((t_grid >= t_cf_start) & (t_grid <= t_cf_nom_end));
            t_in   = t_grid(idx_in);
            r_t_in = r_tgt_all(:, idx_in);
            v_t_in = v_tgt_all(:, idx_in);

            t_ext   = datetime.empty(1, 0);
            t_ext.TimeZone = 'UTC';
            r_t_ext = zeros(3, 0);
            v_t_ext = zeros(3, 0);

            if t_cf_nom_end > t_grid_end
                if ~isempty(t_in)
                    t_ext_start = t_in(end) + dt_grid;
                else
                    t_ext_start = max(t_cf_start, t_grid_end + dt_grid);
                end
                if t_ext_start <= t_cf_nom_end
                    t_ext = t_ext_start : dt_grid : t_cf_nom_end;
                    row_tgt_last = match_prior_tle_row(obs.tgt_tle_tbl, t_grid_end);
                    [r_t_ext, v_t_ext] = propagate_tle_teme(row_tgt_last, t_ext);
                end
            end

            t_uncl   = [t_in,   t_ext];
            r_t_uncl = [r_t_in, r_t_ext];
            v_t_uncl = [v_t_in, v_t_ext];

            if isempty(t_uncl)
                t_uncl = t_cf_start : dt_grid : t_cf_nom_end;
                [r_t_uncl, v_t_uncl] = propagate_tle_teme(row_tgt_post, t_uncl);
            end

            [r_pre_u,  v_pre_u]  = propagate_tle_teme(row_pre,  t_uncl);
            [r_post_u, v_post_u] = propagate_tle_teme(row_post, t_uncl);
            rel_pre_u  = teme_to_ric(r_t_uncl, v_t_uncl, r_pre_u,  v_pre_u,  'IncludeJ2', include_j2);
            rel_post_u = teme_to_ric(r_t_uncl, v_t_uncl, r_post_u, v_post_u, 'IncludeJ2', include_j2);

            min_range_pre_unclamped_m    = min(rel_pre_u.range);
            min_range_post_unclamped_m   = min(rel_post_u.range);
            delta_mean_range_unclamped_m = mean(rel_post_u.range) - mean(rel_pre_u.range);
        else
            min_range_pre_unclamped_m    = min_range_pre_m;
            min_range_post_unclamped_m   = min_range_post_m;
            delta_mean_range_unclamped_m = delta_mean_range_m;
        end

        ev = struct();
        ev.t_ep_start                   = ep.t_ep_start;
        ev.t_ep_end                     = ep.t_ep_end;
        ev.t_ep_rep                     = ep.t_ep_rep;
        ev.t_pre_clean                  = ep.t_pre_clean;
        ev.t_post_clean                 = ep.t_post_clean;
        ev.n_raw_intervals              = ep.n_raw_intervals;
        ev.dv_peak_ms                   = ep.dv_peak_ms;
        ev.dv_sum_ms                    = ep.dv_sum_ms;
        ev.any_non_intersecting         = ep.any_non_intersecting;
        ev.chs_ep_da_m                  = ep.da_net_m;

        ev.range_at_burn_m              = range_at_burn_m;
        ev.r_curv_at_burn_m             = r_curv_at_burn_m;
        ev.I_post_m                     = I_post_m;
        ev.I_pre_post_m                 = I_pre_post_m;
        ev.n_tgt_rads                   = n_tgt;
        ev.T_orb_hr                     = T_orb_hr;
        ev.cf_span_hr                   = cf_span_hr;
        ev.cf_truncated                 = cf_truncated;
        ev.cf_short_span                = cf_short_span;
        ev.tgt_unobs_frac               = tgt_unobs_frac;

        ev.min_range_pre_m              = min_range_pre_m;
        ev.min_range_post_m             = min_range_post_m;
        ev.delta_min_range_m            = delta_min_range_m;
        ev.mean_range_pre_m             = mean_range_pre_m;
        ev.mean_range_post_m            = mean_range_post_m;
        ev.delta_mean_range_m           = delta_mean_range_m;
        ev.min_range_pre_unclamped_m    = min_range_pre_unclamped_m;
        ev.min_range_post_unclamped_m   = min_range_post_unclamped_m;
        ev.delta_mean_range_unclamped_m = delta_mean_range_unclamped_m;

        ev.dt_bar_pre_s                 = dt_bar_pre_s;
        ev.dt_bar_post_s                = dt_bar_post_s;
        ev.dt_pre_min_s                 = dt_pre_min_s;
        ev.dt_post_min_s                = dt_post_min_s;
        ev.tgt_same_interval            = tgt_same_interval;
        ev.u_pre                        = u_pre;
        ev.u_post                       = u_post;

        ev.v_I_sec_pre_ms               = v_I_sec_pre_ms;
        ev.v_I_sec_post_ms              = v_I_sec_post_ms;
        ev.delta_abs_v_sec_ms           = delta_abs_v_sec_ms;

        if isempty(cf_events)
            cf_events = ev;
        else
            cf_events(end+1) = ev; %#ok<AGROW>
        end
    end
end

%% ================= LOCAL HELPERS =================
function v = get_cfg(s, f, d)
    if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function out = ternary(cond, a, b), if cond, out = a; else, out = b; end; end

function row = match_tle_row(tbl, target_dt)
    [~, idx] = min(abs(seconds(tbl.EPOCH_DT - target_dt)));
    row = tbl(idx, :);
end

function Pinv = build_precision_matrices(P_rel_ric, N, sigma_r_m)
Pinv_fallback = diag(1 ./ (sigma_r_m(:).^2));
Pinv = repmat(Pinv_fallback, 1, 1, N);
if isempty(P_rel_ric) || ~isequal(size(P_rel_ric), [3, 3, N])
    return;
end
for k = 1:N
    Pk = 0.5 * (P_rel_ric(:, :, k) + P_rel_ric(:, :, k).');
    if all(isfinite(Pk(:)))
        [L, p] = chol(Pk, 'lower');
        if p == 0 && rcond(L) > 1e-10
            Linv = L \ eye(3);
            Pinv(:, :, k) = Linv.' * Linv;
        end
    end
end
end

function out = eval_safety_block(S, confirmed_mask, Pinv, dt_hr_vec, dt_step_vec, params)
[n_runs, N] = size(S.range);
tau         = params.tau_decay_hr;

f_dist = exp(-S.range ./ params.R_safe_scale_m);

% Correlated 3D Mahalanobis distance using Stage 1 P_rel_ric^-1
has_ric = isfield(S, 'R') && isfield(S, 'I') && isfield(S, 'C') && ...
    isequal(size(S.R), size(S.range)) && ...
    isequal(size(S.I), size(S.range)) && ...
    isequal(size(S.C), size(S.range));
if has_ric
    p11 = reshape(Pinv(1, 1, :), 1, N);
    p22 = reshape(Pinv(2, 2, :), 1, N);
    p33 = reshape(Pinv(3, 3, :), 1, N);
    p12 = reshape(Pinv(1, 2, :), 1, N);
    p13 = reshape(Pinv(1, 3, :), 1, N);
    p23 = reshape(Pinv(2, 3, :), 1, N);
    d2  = p11 .* (S.R.^2) + p22 .* (S.I.^2) + p33 .* (S.C.^2) + ...
        2 * (p12 .* S.R .* S.I + p13 .* S.R .* S.C + p23 .* S.I .* S.C);
    d_mahal = sqrt(max(0, d2));
else
    d_mahal = S.range ./ norm(params.sigma_r_m);
end
f_uncert = exp(-0.5 * (d_mahal ./ 3.0).^2);

% Rotating Hill-frame relative speed everywhere (no inertial switch)
m_vel  = 1.0 + log1p(S.rel_speed_ric ./ params.V_crit_ms);
h_inst = (0.5 * f_dist + 0.5 * f_uncert) .* m_vel;

% Exact ZOH leaky-memory integrator with k = 1 half-step init & variable dt
exposure_ts = zeros(n_runs, N);
if N >= 1 && confirmed_mask(1) && dt_hr_vec(1) > 0
    g1 = h_inst(:, 1) .* (1.0 + 0.25 * double(S.range_rate(:, 1) < 0));
    exposure_ts(:, 1) = g1 .* (tau * (1.0 - exp(-dt_hr_vec(1) / tau)));
end
for k = 2:N
    dt_k    = dt_step_vec(k - 1);
    decay_k = exp(-dt_k / tau);
    if confirmed_mask(k)
        gk = h_inst(:, k) .* (1.0 + 0.25 * double(S.range_rate(:, k) < 0));
        exposure_ts(:, k) = exposure_ts(:, k - 1) * decay_k + ...
            gk .* (tau * (1.0 - decay_k));
    else
        exposure_ts(:, k) = exposure_ts(:, k - 1) * decay_k;
    end
end

conf_idx = find(confirmed_mask);
if isempty(conf_idx)
    out.min_range_km           = NaN(n_runs, 1);
    out.idx_min_global         = NaN;
    out.min_d_mahal_sigma      = NaN(n_runs, 1);
    out.time_inside_3sigma_hr  = zeros(n_runs, 1);
    out.time_inside_R_safe_hr  = zeros(n_runs, 1);
    out.peak_h_inst            = NaN(n_runs, 1);
    out.peak_leaky_exposure_hr = max(exposure_ts, [], 2);
    out.peak_pc_proxy          = NaN(n_runs, 1);
else
    dt_c = dt_hr_vec(conf_idx).';
    [min_range_m, idx_rel]     = min(S.range(:, conf_idx), [], 2);
    out.min_range_km           = min_range_m / 1e3;
    out.idx_min_global         = conf_idx(idx_rel(1));
    out.min_d_mahal_sigma      = min(d_mahal(:, conf_idx), [], 2);
    out.time_inside_3sigma_hr  = double(d_mahal(:, conf_idx) <= 3.0) * dt_c;
    out.time_inside_R_safe_hr  = double(S.range(:, conf_idx) <= params.R_safe_scale_m) * dt_c;
    out.peak_h_inst            = max(h_inst(:, conf_idx), [], 2);
    out.peak_leaky_exposure_hr = max(exposure_ts, [], 2);
    hbr = params.hard_body_rad_m;
    out.peak_pc_proxy          = min(1.0, (hbr ./ max(min_range_m, hbr)).^2 * exp(-1));
end

if n_runs == 1
    h_masked = h_inst;
    h_masked(~confirmed_mask) = NaN;
    d_masked = d_mahal;
    d_masked(~confirmed_mask) = NaN;
    out.h_inst_ts   = h_masked;
    out.exposure_ts = exposure_ts;
    out.d_mahal_ts  = d_masked;
end
end

function key = compute_cf_cache_key(case_tag, t_start, t_end, cf_horizon_days, ...
    cluster_gap_hr, settle_buffer_tles, pre_buffer_tles, n_stencil, include_j2)
key = struct( ...
    'case_tag',           string(case_tag), ...
    't_start',            t_start, ...
    't_end',              t_end, ...
    'cf_horizon_days',    double(cf_horizon_days), ...
    'cluster_gap_hr',     double(cluster_gap_hr), ...
    'settle_buffer_tles', round(double(settle_buffer_tles)), ...
    'pre_buffer_tles',    round(double(pre_buffer_tles)), ...
    'n_stencil',          round(double(n_stencil)), ...
    'include_j2',         logical(include_j2));
end

function tf = is_cache_key_match(k1, k2)
req = {'case_tag', 't_start', 't_end', 'cf_horizon_days', 'cluster_gap_hr', ...
    'settle_buffer_tles', 'pre_buffer_tles', 'n_stencil', 'include_j2'};
tf  = isstruct(k1) && isstruct(k2) && all(isfield(k1, req)) && all(isfield(k2, req));
if ~tf, return; end
tf = (string(k1.case_tag) == string(k2.case_tag)) && ...
    (abs(seconds(k1.t_start - k2.t_start)) <= 1e-6) && ...
    (abs(seconds(k1.t_end   - k2.t_end))   <= 1e-6) && ...
    (abs(k1.cf_horizon_days - k2.cf_horizon_days) <= 1e-12) && ...
    (abs(k1.cluster_gap_hr  - k2.cluster_gap_hr)  <= 1e-12) && ...
    (k1.settle_buffer_tles == k2.settle_buffer_tles) && ...
    (k1.pre_buffer_tles    == k2.pre_buffer_tles) && ...
    (k1.n_stencil          == k2.n_stencil) && ...
    (logical(k1.include_j2) == logical(k2.include_j2));
end

function [a_pre_v, a_post_v, a_tgt] = compute_periodic_sma_at_epoch(row_pre, row_post, row_tgt, t_center, N_st, mu)
[r_t0, v_t0] = propagate_tle_teme(row_tgt, t_center);
a_t0         = 1 / (2 / norm(r_t0) - dot(v_t0, v_t0) / mu);
T_orb_0      = 2 * pi * sqrt((a_t0^3) / mu);

% Shared half-open periodic 1-orbit stencil centered at t_post_clean
frac      = -0.5 + (0:(N_st - 1)) / N_st;
t_stencil = t_center + seconds(frac * T_orb_0);

[r_pre,  v_pre]  = propagate_tle_teme(row_pre,  t_stencil);
[r_post, v_post] = propagate_tle_teme(row_post, t_stencil);
[r_tgt,  v_tgt]  = propagate_tle_teme(row_tgt,  t_stencil);

a_pre_vec  = 1 ./ (2 ./ vecnorm(r_pre,  2, 1) - sum(v_pre.^2,  1) ./ mu);
a_post_vec = 1 ./ (2 ./ vecnorm(r_post, 2, 1) - sum(v_post.^2, 1) ./ mu);
a_tgt_vec  = 1 ./ (2 ./ vecnorm(r_tgt,  2, 1) - sum(v_tgt.^2,  1) ./ mu);

a_pre_vec(a_pre_vec <= 0)   = NaN;
a_post_vec(a_post_vec <= 0) = NaN;
a_tgt_vec(a_tgt_vec <= 0)   = NaN;

a_pre_v  = mean(a_pre_vec,  'omitnan');
a_post_v = mean(a_post_vec, 'omitnan');
a_tgt    = mean(a_tgt_vec,  'omitnan');
end

function row = match_prior_tle_row(tbl, target_dt)
valid = find(tbl.EPOCH_DT <= target_dt);
if ~isempty(valid)
    idx = valid(end);
else
    idx = 1;
end
row = tbl(idx, :);
end

function out = compute_coincidence_baseline(elig_tgt_eps, t_start, t_end, min_lag_hr, react_win_hr, n_hostile, n_reactive)
total_sec = seconds(t_end - t_start);
if isempty(elig_tgt_eps) || total_sec <= 0
    p_coinc = 0.0;
else
    n_t  = numel(elig_tgt_eps);
    iv   = zeros(n_t, 2);
    keep = false(n_t, 1);
    for j = 1:n_t
        a = seconds((elig_tgt_eps(j).t_ep_rep + hours(min_lag_hr))   - t_start);
        b = seconds((elig_tgt_eps(j).t_ep_rep + hours(react_win_hr)) - t_start);
        a = max(0.0, a);
        b = min(total_sec, b);
        if b > a
            iv(j, :) = [a, b];
            keep(j)  = true;
        end
    end
    iv = iv(keep, :);
    if isempty(iv)
        p_coinc = 0.0;
    else
        iv        = sortrows(iv, 1);
        cur_a     = iv(1, 1);
        cur_b     = iv(1, 2);
        union_sec = 0.0;
        for j = 2:size(iv, 1)
            if iv(j, 1) <= cur_b
                cur_b = max(cur_b, iv(j, 2));
            else
                union_sec = union_sec + (cur_b - cur_a);
                cur_a     = iv(j, 1);
                cur_b     = iv(j, 2);
            end
        end
        union_sec = union_sec + (cur_b - cur_a);
        p_coinc   = min(1.0, max(0.0, union_sec / total_sec));
    end
end

expected_reactive = n_hostile * p_coinc;
excess_reactive   = max(0.0, n_reactive - expected_reactive);

% Exact upper-tail binomial p-value P(X >= n_reactive) via base MATLAB betainc
if n_hostile <= 0
    binom_p_value = NaN;
elseif n_reactive <= 0
    binom_p_value = 1.0;
elseif n_reactive > n_hostile
    binom_p_value = 0.0;
elseif p_coinc <= 0
    binom_p_value = 0.0;
elseif p_coinc >= 1
    binom_p_value = 1.0;
else
    binom_p_value = betainc(p_coinc, n_reactive, n_hostile - n_reactive + 1);
end

out = struct( ...
    'p_coinc',           p_coinc, ...
    'expected_reactive', expected_reactive, ...
    'excess_reactive',   excess_reactive, ...
    'binom_p_value',     binom_p_value);
end

function dt_hr_vec = compute_trapezoidal_dt_hr(t_grid)
N = numel(t_grid);
if N <= 1
    dt_hr_vec = zeros(1, N);
    return;
end
d = hours(diff(t_grid(:).'));
dt_hr_vec = zeros(1, N);
dt_hr_vec(1)     = 0.5 * d(1);
dt_hr_vec(2:N-1) = 0.5 * (d(1:N-2) + d(2:N-1));
dt_hr_vec(N)     = 0.5 * d(N-1);
end

function ci = empirical_ci95(x)
xf = sort(x(isfinite(x)));
n  = numel(xf);
if n == 0
    ci = [NaN, NaN];
elseif n == 1
    ci = [xf, xf];
else
    p  = ((0.5:1:(n - 0.5)) / n).';
    q  = interp1(p, xf, [0.025, 0.975], 'linear', 'extrap');
    ci = [max(xf(1), min(xf(end), q(1))), max(xf(1), min(xf(end), q(2)))];
end
end

function [peak_hr, is_short] = compute_peak_rolling_dwell_1d(t_grid, active_mask, dt_hr_vec, W_roll_hr)
N = numel(t_grid);
if N == 0 || W_roll_hr <= 0
    peak_hr  = 0.0;
    is_short = true;
    return;
end
m = double(logical(active_mask(:).'));
if N == 1
    peak_hr  = m(1) * dt_hr_vec(1);
    is_short = true;
    return;
end
t_hr = hours(t_grid(:).' - t_grid(1));
if any(diff(t_hr) <= 0)
    [t_ref, ia] = unique(t_hr); % Sorted unique timestamps for interp1 safety
    if numel(t_ref) < 2
        peak_hr  = sum(m .* dt_hr_vec(:).');
        is_short = true;
        return;
    end
    m_ref = m(ia(:).');
else
    t_ref = t_hr;
    m_ref = m;
end
span_hr  = t_ref(end) - t_ref(1);
is_short = (span_hr < W_roll_hr - 1e-9);
if span_hr <= W_roll_hr + 1e-9
    peak_hr = sum(m .* dt_hr_vec(:).');
    return;
end
w_seg   = 0.5 * (m_ref(1:end-1) + m_ref(2:end)) .* diff(t_ref);
cum_hr  = [0.0, cumsum(w_seg)];
peak_hr = 0.0;

t_end   = t_ref + W_roll_hr;
valid_l = t_end <= (t_ref(end) + 1e-9);
if any(valid_l)
    cum_end = interp1(t_ref, cum_hr, min(t_end(valid_l), t_ref(end)), 'linear');
    peak_hr = max(peak_hr, max(cum_end - cum_hr(valid_l)));
end
t_beg   = t_ref - W_roll_hr;
valid_r = t_beg >= (t_ref(1) - 1e-9);
if any(valid_r)
    cum_beg = interp1(t_ref, cum_hr, max(t_beg(valid_r), t_ref(1)), 'linear');
    peak_hr = max(peak_hr, max(cum_hr(valid_r) - cum_beg));
end
peak_hr = max(0.0, peak_hr);
end