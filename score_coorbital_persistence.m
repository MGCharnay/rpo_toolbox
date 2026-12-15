function out = score_coorbital_persistence(obs, cfg, mc)
% SCORE_COORBITAL_PERSISTENCE  Stage 2 symmetric, strictly duration-invariant
% Co-Orbital Persistence Index:
%   1) Universal 3D Euclidean persistence (out.P_sym, out.tier, out.ci95)
%   2) Universal mutual orbital-plane angle (out.mutual_plane_deg)
%   3) GEO-only 2D radial-longitudinal slot companion channel (out.geo_slot)
%      detecting equatorial inspectors parked on inclined GEO targets
%      (plane-gated at tier level via geo_slot_max_plane_deg, default 5.0 deg)
%
%   out = score_coorbital_persistence(obs)
%   out = score_coorbital_persistence(obs, cfg)
%   out = score_coorbital_persistence(obs, cfg, mc)

    if nargin < 2 || isempty(cfg), cfg = struct(); end
    if nargin < 3 || isempty(mc)
        mc = get_opt(cfg, 'mc', []);
    end

    %% 0. Infer Symmetric Pair Regime & Orbital Period
    a_med_t = median(obs.s_tgt.a, 'omitnan');
    a_med_c = median(obs.s_chs.a, 'omitnan');
    a_med   = mean([a_med_t, a_med_c], 'omitnan');
    reg_def = get_regime_defaults(a_med);
    regime  = reg_def.regime;

    case_tag = "";
    if isfield(obs, 'meta') && isfield(obs.meta, 'case_tag') && ~isempty(obs.meta.case_tag)
        case_tag = string(obs.meta.case_tag);
    end

    mu = 3.986004418e14;
    if isfinite(a_med) && a_med > 0
        T_orb_hr = (2 * pi * sqrt((a_med^3) / mu)) / 3600.0;
    else
        T_orb_hr = 23.9344696; % Sidereal GEO fallback [hr]
    end

    %% 1. Tunable Stage 2 Parameters (Regime Defaults)
    R_slot_m       = get_opt(cfg, 'R_slot_m',               reg_def.R_slot_m);
    R_prox_m       = get_opt(cfg, 'R_prox_m',               reg_def.R_prox_m);
    W_roll_days    = get_opt(cfg, 'W_roll_days',            reg_def.W_roll_days);
    W_roll_hr      = W_roll_days * 24.0;
    sigma_soft_km  = get_opt(cfg, 'sigma_soft_km',          reg_def.sigma_soft_km);
    pres_roll_frac = get_opt(cfg, 'pres_roll_frac',         reg_def.pres_roll_frac);
    slot_roll_frac = get_opt(cfg, 'slot_roll_frac',         reg_def.slot_roll_frac);
    max_plane_deg  = get_opt(cfg, 'geo_slot_max_plane_deg', reg_def.geo_slot_max_plane_deg);
    a_geo_ref_m    = 42164e3; % Fixed nominal GEO radius for symmetric longitudinal arc [m]

    w_prox  = get_opt(cfg, 'w_prox',  0.40);
    w_slot  = get_opt(cfg, 'w_slot',  0.30);
    w_close = get_opt(cfg, 'w_close', 0.30);
    w_sum   = w_prox + w_slot + w_close;
    assert(w_sum > 0, 'Persistence weights (w_prox + w_slot + w_close) must be positive.');
    w_prox  = w_prox  / w_sum;
    w_slot  = w_slot  / w_sum;
    w_close = w_close / w_sum;

    chunk_rows = max(1, round(get_opt(cfg, 'mc_chunk_rows', 100)));

    %% 2. Shared Time Grid, Confirmed Mask & Universal Mutual Plane Angle
    t_grid = obs.t_grid(:).';
    N      = numel(t_grid);
    if isfield(obs, 'confirmed_mask') && numel(obs.confirmed_mask) == N
        confirmed_mask = logical(obs.confirmed_mask(:).');
    else
        confirmed_mask = ~logical(obs.rel.unobserved_transfer(:).');
    end
    dt_hr_vec = compute_trapezoidal_dt_hr(t_grid);

    [r_tgt_icrf, v_tgt_icrf] = extract_rv_icrf(obs.s_tgt);
    [r_chs_icrf, v_chs_icrf] = extract_rv_icrf(obs.s_chs);
    mutual_plane_deg = compute_mutual_plane_deg(r_tgt_icrf, v_tgt_icrf, r_chs_icrf, v_chs_icrf, confirmed_mask);

    params = struct( ...
        'R_slot_m',      R_slot_m, ...
        'R_prox_m',      R_prox_m, ...
        'W_roll_hr',     W_roll_hr, ...
        'sigma_soft_km', sigma_soft_km, ...
        'w_prox',        w_prox, ...
        'w_slot',        w_slot, ...
        'w_close',       w_close, ...
        'T_orb_hr',      T_orb_hr, ...
        'chunk_rows',    chunk_rows);

    %% 3. Universal 3D Deterministic Evaluation
    det = eval_persistence_block(obs.rel.range(:).', confirmed_mask, t_grid, dt_hr_vec, params);

    if ~isfinite(det.P_sym)
        tier = "UNCONFIRMED";
    elseif det.f_slot_roll >= slot_roll_frac
        tier = "T2_Slot_CoOrbital";
    elseif det.f_prox_roll >= pres_roll_frac
        tier = "T1_Prox_CoOrbital";
    elseif det.is_short_window && isfinite(det.dwell_prox_frac) && (det.dwell_prox_frac >= pres_roll_frac)
        tier = "INSUFFICIENT_SPAN";
    else
        tier = "T0_Transient";
    end

    %% 4. Universal 3D Monte Carlo 95% CIs
    has_mc_range = ~isempty(mc) && isstruct(mc) && isfield(mc, 'range') && size(mc.range, 2) == N;
    mc_mask      = confirmed_mask;
    mc_dt        = dt_hr_vec;
    ci95         = struct();
    if has_mc_range
        if isfield(mc, 'valid_mask') && numel(mc.valid_mask) == N
            mc_mask = logical(mc.valid_mask(:).');
        end
        if isfield(mc, 'dt_hr') && numel(mc.dt_hr) == N
            mc_dt = mc.dt_hr(:).';
        end

        mc_eval = eval_persistence_block(mc.range, mc_mask, t_grid, mc_dt, params);
        ci95    = pack_ci95_struct(mc_eval);
    end

    %% 5. GEO-Only 2D Radial-Longitudinal Slot Companion Channel (out.geo_slot)
    geo_slot = struct( ...
        'P_sym',                   NaN, ...
        'tier',                    "", ...
        'flag_sustained_prox',     false, ...
        'flag_sustained_slot',     false, ...
        'f_prox_roll',             NaN, ...
        'f_slot_roll',             NaN, ...
        'c_roll',                  NaN, ...
        'r_harm_soft_km',          NaN, ...
        'peak_roll_dwell_prox_hr', NaN, ...
        'peak_roll_dwell_slot_hr', NaN, ...
        'dwell_prox_hr',           NaN, ...
        'dwell_slot_hr',           NaN, ...
        'dwell_prox_frac',         NaN, ...
        'dwell_slot_frac',         NaN, ...
        'dwell_prox_orbits',       NaN, ...
        'dwell_slot_orbits',       NaN, ...
        'max_plane_deg',           max_plane_deg, ...
        'plane_mismatch',          false, ...
        'ci95',                    struct());

    if regime == "GEO" && ~isempty(r_tgt_icrf) && ~isempty(r_chs_icrf) && ...
       size(r_tgt_icrf, 2) == N && size(r_chs_icrf, 2) == N

        % Exact symmetric radial-longitudinal distance (plain confirmed_mask -> always finite)
        r_geo_det = compute_geo_slot_range_det(r_tgt_icrf, r_chs_icrf, a_geo_ref_m);
        det_2d    = eval_persistence_block(r_geo_det, confirmed_mask, t_grid, dt_hr_vec, params);

        plane_mismatch = isfinite(mutual_plane_deg) && isfinite(max_plane_deg) && ...
                         (mutual_plane_deg > max_plane_deg);
        would_flag_2d  = (det_2d.f_slot_roll >= slot_roll_frac) || ...
                         (det_2d.f_prox_roll >= pres_roll_frac) || ...
                         (det_2d.is_short_window && isfinite(det_2d.dwell_prox_frac) && ...
                          (det_2d.dwell_prox_frac >= pres_roll_frac));

        if ~isfinite(det_2d.P_sym)
            geo_tier = "UNCONFIRMED";
        elseif would_flag_2d && plane_mismatch
            geo_tier = "PLANE_MISMATCH";
        elseif det_2d.f_slot_roll >= slot_roll_frac
            geo_tier = "T2_Slot_CoOrbital";
        elseif det_2d.f_prox_roll >= pres_roll_frac
            geo_tier = "T1_Prox_CoOrbital";
        elseif det_2d.is_short_window && isfinite(det_2d.dwell_prox_frac) && (det_2d.dwell_prox_frac >= pres_roll_frac)
            geo_tier = "INSUFFICIENT_SPAN";
        else
            geo_tier = "T0_Transient";
        end

        geo_ci95 = struct();
        has_mc_ric = has_mc_range && ~isempty(v_tgt_icrf) && size(v_tgt_icrf, 2) == N && ...
            isfield(mc, 'R') && isfield(mc, 'I') && isfield(mc, 'C') && ...
            isequal(size(mc.R), size(mc.range)) && ...
            isequal(size(mc.I), size(mc.range)) && ...
            isequal(size(mc.C), size(mc.range));
        if has_mc_ric
            r_geo_mc   = build_geo_slot_range_mc(r_tgt_icrf, v_tgt_icrf, mc.R, mc.I, mc.C, a_geo_ref_m, chunk_rows);
            mc_eval_2d = eval_persistence_block(r_geo_mc, mc_mask, t_grid, mc_dt, params);
            clear r_geo_mc
            geo_ci95   = pack_ci95_struct(mc_eval_2d);
        end

        geo_slot.P_sym                   = det_2d.P_sym;
        geo_slot.tier                    = geo_tier;
        geo_slot.flag_sustained_prox     = ~plane_mismatch && isfinite(det_2d.f_prox_roll) && (det_2d.f_prox_roll >= pres_roll_frac);
        geo_slot.flag_sustained_slot     = ~plane_mismatch && isfinite(det_2d.f_slot_roll) && (det_2d.f_slot_roll >= slot_roll_frac);
        geo_slot.f_prox_roll             = det_2d.f_prox_roll;
        geo_slot.f_slot_roll             = det_2d.f_slot_roll;
        geo_slot.c_roll                  = det_2d.c_roll;
        geo_slot.r_harm_soft_km          = det_2d.r_harm_soft_km;
        geo_slot.peak_roll_dwell_prox_hr = det_2d.peak_roll_dwell_prox_hr;
        geo_slot.peak_roll_dwell_slot_hr = det_2d.peak_roll_dwell_slot_hr;
        geo_slot.dwell_prox_hr           = det_2d.dwell_prox_hr;
        geo_slot.dwell_slot_hr           = det_2d.dwell_slot_hr;
        geo_slot.dwell_prox_frac         = det_2d.dwell_prox_frac;
        geo_slot.dwell_slot_frac         = det_2d.dwell_slot_frac;
        geo_slot.dwell_prox_orbits       = det_2d.dwell_prox_orbits;
        geo_slot.dwell_slot_orbits       = det_2d.dwell_slot_orbits;
        geo_slot.plane_mismatch          = plane_mismatch;
        geo_slot.ci95                    = geo_ci95;
    end

    %% 6. Package Auditable Output Struct (Stage 2 Contract)
    out.meta = struct( ...
        'regime',                 regime, ...
        'case_tag',               case_tag, ...
        'a_med_m',                a_med, ...
        'T_orb_hr',               T_orb_hr, ...
        'R_slot_m',               R_slot_m, ...
        'R_prox_m',               R_prox_m, ...
        'W_roll_days',            W_roll_days, ...
        'W_roll_hr',              W_roll_hr, ...
        'sigma_soft_km',          sigma_soft_km, ...
        'geo_slot_max_plane_deg', max_plane_deg, ...
        'weights',                [w_prox, w_slot, w_close], ...
        'confirmed_days',         det.confirmed_hr / 24.0, ...
        'short_window_flag',      det.is_short_window);

    out.P_sym                   = det.P_sym;
    out.tier                    = tier;
    out.flag_sustained_prox     = isfinite(det.f_prox_roll) && (det.f_prox_roll >= pres_roll_frac);
    out.flag_sustained_slot     = isfinite(det.f_slot_roll) && (det.f_slot_roll >= slot_roll_frac);
    out.mutual_plane_deg        = mutual_plane_deg;

    out.f_prox_roll             = det.f_prox_roll;
    out.f_slot_roll             = det.f_slot_roll;
    out.c_roll                  = det.c_roll;
    out.r_harm_soft_km          = det.r_harm_soft_km;

    out.peak_roll_dwell_prox_hr = det.peak_roll_dwell_prox_hr;
    out.peak_roll_dwell_slot_hr = det.peak_roll_dwell_slot_hr;
    out.dwell_prox_hr           = det.dwell_prox_hr;
    out.dwell_slot_hr           = det.dwell_slot_hr;
    out.dwell_prox_frac         = det.dwell_prox_frac;
    out.dwell_slot_frac         = det.dwell_slot_frac;
    out.dwell_prox_orbits       = det.dwell_prox_orbits;
    out.dwell_slot_orbits       = det.dwell_slot_orbits;

    out.ci95                    = ci95;
    out.geo_slot                = geo_slot;
    out.cache                   = []; % Purely range/position-based; no propagation cache required
end

%% ================= LOCAL HELPERS =================

function res = eval_persistence_block(range_mat, valid_mask, t_grid, dt_hr_vec, p)
    [n_runs, N]  = size(range_mat);
    valid_mask   = logical(valid_mask(:).');
    dt_hr_vec    = dt_hr_vec(:).';
    dt_col       = dt_hr_vec.';
    confirmed_hr = sum(dt_hr_vec(valid_mask));

    res.confirmed_hr = confirmed_hr;
    if confirmed_hr <= 0 || N == 0
        res.P_sym                   = NaN(n_runs, 1);
        res.f_prox_roll             = NaN(n_runs, 1);
        res.f_slot_roll             = NaN(n_runs, 1);
        res.c_roll                  = NaN(n_runs, 1);
        res.r_harm_soft_km          = NaN(n_runs, 1);
        res.peak_roll_dwell_prox_hr = NaN(n_runs, 1);
        res.peak_roll_dwell_slot_hr = NaN(n_runs, 1);
        res.dwell_prox_hr           = zeros(n_runs, 1);
        res.dwell_slot_hr           = zeros(n_runs, 1);
        res.dwell_prox_frac         = NaN(n_runs, 1);
        res.dwell_slot_frac         = NaN(n_runs, 1);
        res.dwell_prox_orbits       = zeros(n_runs, 1);
        res.dwell_slot_orbits       = zeros(n_runs, 1);
        res.is_short_window         = true;
        return;
    end

    % Precompute 1D continuous-time rolling-window schedule once for all runs
    sched = build_rolling_schedule(t_grid, p.W_roll_hr);

    R_prox_km  = p.R_prox_m / 1e3;
    R_eff_km   = hypot(R_prox_km, p.sigma_soft_km);
    log_denom  = log(R_eff_km / p.sigma_soft_km);
    conf_idx   = find(valid_mask);
    dt_conf    = dt_col(conf_idx);

    dwell_prox_hr  = zeros(n_runs, 1);
    dwell_slot_hr  = zeros(n_runs, 1);
    peak_prox_hr   = zeros(n_runs, 1);
    peak_slot_hr   = zeros(n_runs, 1);
    peak_close_hr  = zeros(n_runs, 1);
    r_harm_soft_km = NaN(n_runs, 1);

    % Chunked evaluation keeps peak temporary RAM < 100 MB on 1-min LEO MC runs
    for r0 = 1:p.chunk_rows:n_runs
        r1  = min(n_runs, r0 + p.chunk_rows - 1);
        sub = range_mat(r0:r1, :);

        fin_sub = isfinite(sub);
        in_prox = fin_sub & (sub <= p.R_prox_m) & valid_mask;
        if ~any(in_prox(:))
            continue; % Zero-dwell chunk: all proximity/slot/closeness terms are identically zero
        end
        in_slot = fin_sub & (sub <= p.R_slot_m) & valid_mask;

        dp_hr = double(in_prox) * dt_col;
        dwell_prox_hr(r0:r1) = dp_hr;
        peak_prox_hr(r0:r1)  = apply_rolling_schedule(in_prox, dt_col, sched);

        if any(in_slot(:))
            dwell_slot_hr(r0:r1) = double(in_slot) * dt_col;
            peak_slot_hr(r0:r1)  = apply_rolling_schedule(in_slot, dt_col, sched);
        end

        % Rolling noise-softened log-closeness (strictly duration-invariant)
        if log_denom > 0
            c_inst          = zeros(size(sub));
            r_eff_sub       = hypot(sub(in_prox) / 1e3, p.sigma_soft_km);
            c_vals          = log(R_eff_km ./ r_eff_sub) ./ log_denom;
            c_inst(in_prox) = min(1.0, max(0.0, c_vals));
            peak_close_hr(r0:r1) = apply_rolling_schedule(c_inst, dt_col, sched);
        end

        % Readable full-window softened harmonic distance diagnostic (0/0 -> NaN)
        ip_conf = in_prox(:, conf_idx);
        if any(ip_conf(:))
            sub_conf       = sub(:, conf_idx);
            inv_r          = zeros(size(ip_conf));
            inv_r(ip_conf) = 1.0 ./ hypot(sub_conf(ip_conf) / 1e3, p.sigma_soft_km);
            inv_int        = inv_r * dt_conf;
            has_d          = (dp_hr > 0) & (inv_int > 0);
            if any(has_d)
                rh_chunk        = NaN(r1 - r0 + 1, 1);
                rh_chunk(has_d) = dp_hr(has_d) ./ inv_int(has_d);
                r_harm_soft_km(r0:r1) = rh_chunk;
            end
        end
    end

    f_prox_roll = min(1.0, max(0.0, peak_prox_hr  ./ p.W_roll_hr));
    f_slot_roll = min(1.0, max(0.0, peak_slot_hr  ./ p.W_roll_hr));
    c_roll      = min(1.0, max(0.0, peak_close_hr ./ p.W_roll_hr));

    P_sym = p.w_prox  .* f_prox_roll + ...
            p.w_slot  .* f_slot_roll + ...
            p.w_close .* c_roll;

    res.P_sym                   = P_sym;
    res.f_prox_roll             = f_prox_roll;
    res.f_slot_roll             = f_slot_roll;
    res.c_roll                  = c_roll;
    res.r_harm_soft_km          = r_harm_soft_km;
    res.peak_roll_dwell_prox_hr = peak_prox_hr;
    res.peak_roll_dwell_slot_hr = peak_slot_hr;
    res.dwell_prox_hr           = dwell_prox_hr;
    res.dwell_slot_hr           = dwell_slot_hr;
    res.dwell_prox_frac         = dwell_prox_hr ./ confirmed_hr;
    res.dwell_slot_frac         = dwell_slot_hr ./ confirmed_hr;
    res.dwell_prox_orbits       = dwell_prox_hr ./ p.T_orb_hr;
    res.dwell_slot_orbits       = dwell_slot_hr ./ p.T_orb_hr;
    res.is_short_window         = sched.is_short;
end

function sched = build_rolling_schedule(t_grid, W_roll_hr)
    N = numel(t_grid);
    sched = struct('mode', "full_sum", 'is_short', true, 'col_idx', [], ...
        'd_ref', [], 'win_steps', 0, 'valid_l', [], 'il', [], 'al', [], ...
        'valid_r', [], 'ir', [], 'ar', []);

    if N <= 1 || W_roll_hr <= 0
        return;
    end

    t_hr = hours(t_grid(:).' - t_grid(1));
    if any(diff(t_hr) <= 0)
        [t_ref, ia] = unique(t_hr); % Sorted unique timestamps for discretize safety
        if numel(t_ref) < 2
            return;
        end
        sched.col_idx = ia(:).';
    else
        t_ref = t_hr;
    end

    span_hr        = t_ref(end) - t_ref(1);
    sched.is_short = (span_hr < W_roll_hr - 1e-9);
    if span_hr <= W_roll_hr + 1e-9
        return;
    end

    d_ref       = diff(t_ref);
    sched.d_ref = d_ref;

    % Exact integer-offset fast path on uniform grids (e.g., 1-min LEO, 15-min GEO)
    dt_med    = median(d_ref);
    is_unif   = (dt_med > 0) && all(abs(d_ref - dt_med) <= 1e-6 * max(1.0, dt_med));
    win_steps = round(W_roll_hr / dt_med);
    if is_unif && (win_steps >= 1) && (win_steps < numel(t_ref)) && ...
       (abs(win_steps * dt_med - W_roll_hr) <= 1e-6 * W_roll_hr)
        sched.mode      = "sliding_uniform";
        sched.win_steps = win_steps;
        return;
    end

    % General non-uniform grid: left- and right-anchored linear interpolation
    sched.mode = "sliding";

    t_end   = t_ref + W_roll_hr;
    valid_l = find(t_end <= (t_ref(end) + 1e-9));
    if ~isempty(valid_l)
        te_q = min(max(t_end(valid_l), t_ref(1)), t_ref(end));
        il   = discretize(te_q, t_ref);
        al   = (te_q - t_ref(il)) ./ max(t_ref(il + 1) - t_ref(il), 1e-15);
        sched.valid_l = valid_l;
        sched.il      = il;
        sched.al      = al;
    end

    t_beg   = t_ref - W_roll_hr;
    valid_r = find(t_beg >= (t_ref(1) - 1e-9));
    if ~isempty(valid_r)
        tb_q = min(max(t_beg(valid_r), t_ref(1)), t_ref(end));
        ir   = discretize(tb_q, t_ref);
        ar   = (tb_q - t_ref(ir)) ./ max(t_ref(ir + 1) - t_ref(ir), 1e-15);
        sched.valid_r = valid_r;
        sched.ir      = ir;
        sched.ar      = ar;
    end
end

function pk = apply_rolling_schedule(val_mat, dt_col, sched)
    if ~any(val_mat(:))
        pk = zeros(size(val_mat, 1), 1);
        return;
    end

    if sched.mode == "full_sum"
        pk = double(val_mat) * dt_col;
        return;
    end

    if isempty(sched.col_idx)
        m = double(val_mat);
    else
        m = double(val_mat(:, sched.col_idx));
    end

    w_seg = 0.5 * (m(:, 1:end-1) + m(:, 2:end)) .* sched.d_ref;
    cum   = [zeros(size(m, 1), 1), cumsum(w_seg, 2)];

    if sched.mode == "sliding_uniform"
        ws = sched.win_steps;
        pk = max(0.0, max(cum(:, (ws + 1):end) - cum(:, 1:(end - ws)), [], 2));
        return;
    end

    pk = zeros(size(m, 1), 1);
    if ~isempty(sched.valid_l)
        cum_end = cum(:, sched.il) + sched.al .* (cum(:, sched.il + 1) - cum(:, sched.il));
        pk      = max(pk, max(cum_end - cum(:, sched.valid_l), [], 2));
    end
    if ~isempty(sched.valid_r)
        cum_beg = cum(:, sched.ir) + sched.ar .* (cum(:, sched.ir + 1) - cum(:, sched.ir));
        pk      = max(pk, max(cum(:, sched.valid_r) - cum_beg, [], 2));
    end
    pk = max(0.0, pk);
end

function [r_icrf, v_icrf] = extract_rv_icrf(s)
    r_icrf = [];
    v_icrf = [];
    if ~isstruct(s), return; end
    if isfield(s, 'r_icrf') && ~isempty(s.r_icrf)
        r_icrf = s.r_icrf;
    elseif isfield(s, 'r_teme') && ~isempty(s.r_teme)
        r_icrf = s.r_teme;
    end
    if isfield(s, 'v_icrf') && ~isempty(s.v_icrf)
        v_icrf = s.v_icrf;
    elseif isfield(s, 'v_teme') && ~isempty(s.v_teme)
        v_icrf = s.v_teme;
    end
end

function mpd = compute_mutual_plane_deg(r_t, v_t, r_c, v_c, confirmed_mask)
    mpd = NaN;
    if isempty(r_t) || isempty(v_t) || isempty(r_c) || isempty(v_c)
        return;
    end
    N = numel(confirmed_mask);
    if size(r_t, 2) ~= N || size(v_t, 2) ~= N || size(r_c, 2) ~= N || size(v_c, 2) ~= N
        return;
    end
    h_t     = cross(r_t, v_t, 1);
    h_c     = cross(r_c, v_c, 1);
    ht_norm = vecnorm(h_t, 2, 1);
    hc_norm = vecnorm(h_c, 2, 1);
    valid_h = logical(confirmed_mask(:).') & isfinite(ht_norm) & isfinite(hc_norm) & ...
              (ht_norm > 0) & (hc_norm > 0);
    if ~any(valid_h)
        return;
    end
    ht_u   = h_t(:, valid_h) ./ ht_norm(valid_h);
    hc_u   = h_c(:, valid_h) ./ hc_norm(valid_h);
    cos_th = max(-1.0, min(1.0, sum(ht_u .* hc_u, 1)));
    mpd    = median(rad2deg(acos(cos_th)), 'omitnan');
end

function r_geo = compute_geo_slot_range_det(r_t, r_c, a_geo_m)
    drad  = vecnorm(r_c, 2, 1) - vecnorm(r_t, 2, 1);
    lon_t = atan2(r_t(2, :), r_t(1, :));
    lon_c = atan2(r_c(2, :), r_c(1, :));
    dlon  = atan2(sin(lon_c - lon_t), cos(lon_c - lon_t));
    r_geo = hypot(drad, a_geo_m .* abs(dlon));
end

function r_geo_mc = build_geo_slot_range_mc(r_t, v_t, mc_R, mc_I, mc_C, a_geo_m, chunk_rows)
    [n_mc, N] = size(mc_R);
    r_t_norm  = vecnorm(r_t, 2, 1);
    R_hat     = r_t ./ max(r_t_norm, 1e-12);
    h_t       = cross(r_t, v_t, 1);
    C_hat     = h_t ./ max(vecnorm(h_t, 2, 1), 1e-12);
    I_hat     = cross(C_hat, R_hat, 1);
    lon_t     = atan2(r_t(2, :), r_t(1, :));

    rt_x = r_t(1, :);  rt_y = r_t(2, :);  rt_z = r_t(3, :);
    Rx   = R_hat(1, :); Ry  = R_hat(2, :); Rz  = R_hat(3, :);
    Ix   = I_hat(1, :); Iy  = I_hat(2, :); Iz  = I_hat(3, :);
    Cx   = C_hat(1, :); Cy  = C_hat(2, :); Cz  = C_hat(3, :);

    r_geo_mc = zeros(n_mc, N);
    for r0 = 1:chunk_rows:n_mc
        r1 = min(n_mc, r0 + chunk_rows - 1);
        Rk = mc_R(r0:r1, :);
        Ik = mc_I(r0:r1, :);
        Ck = mc_C(r0:r1, :);

        % Direct Target-RIC to ICRF reconstruction: r_c_mc = r_t + R*R_hat + I*I_hat + C*C_hat
        xc = rt_x + Rk .* Rx + Ik .* Ix + Ck .* Cx;
        yc = rt_y + Rk .* Ry + Ik .* Iy + Ck .* Cy;
        zc = rt_z + Rk .* Rz + Ik .* Iz + Ck .* Cz;

        rc_norm = sqrt(xc.^2 + yc.^2 + zc.^2);
        lon_c   = atan2(yc, xc);
        dlon    = atan2(sin(lon_c - lon_t), cos(lon_c - lon_t));

        r_geo_mc(r0:r1, :) = hypot(rc_norm - r_t_norm, a_geo_m .* abs(dlon));
    end
end

function ci_out = pack_ci95_struct(ev)
    ci_out = struct( ...
        'P_sym',                   empirical_ci95(ev.P_sym), ...
        'f_prox_roll',             empirical_ci95(ev.f_prox_roll), ...
        'f_slot_roll',             empirical_ci95(ev.f_slot_roll), ...
        'c_roll',                  empirical_ci95(ev.c_roll), ...
        'peak_roll_dwell_prox_hr', empirical_ci95(ev.peak_roll_dwell_prox_hr), ...
        'peak_roll_dwell_slot_hr', empirical_ci95(ev.peak_roll_dwell_slot_hr), ...
        'r_harm_soft_km',          empirical_ci95(ev.r_harm_soft_km), ...
        'r_harm_valid_draw_frac',  mean(isfinite(ev.r_harm_soft_km)), ...
        'dwell_prox_orbits',       empirical_ci95(ev.dwell_prox_orbits), ...
        'dwell_slot_orbits',       empirical_ci95(ev.dwell_slot_orbits));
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

function v = get_opt(s, f, d)
    if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end