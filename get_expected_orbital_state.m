function final_state = get_expected_orbital_state(csv_filepath, target_epochs, opts)
% GET_EXPECTED_ORBITAL_STATE Estimate orbital state(s) in ICRF for scalar or array epochs.
%
%   final_state = get_expected_orbital_state(csv_filepath, target_epochs)
%   final_state = get_expected_orbital_state(csv_filepath, target_epochs, opts)
%
%   NOTE: .r_teme and .v_teme are retained as aliases of .r_icrf and .v_icrf for
%   backward compatibility with downstream callers.

    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = apply_default_opts(opts);

    % 1. Read CSV & Enforce Input Space-Track Guardrails (ONCE)
    data = readtable(csv_filepath, 'TextType', 'string');
    assert(~isempty(data), 'CSV file "%s" contains no rows.', csv_filepath);
    assert(all(strtrim(data.REF_FRAME) == "TEME"), ...
        'Input CSV contains non-TEME reference frames. All rows must satisfy REF_FRAME == "TEME".');
    orig_norad_ids = unique(data.NORAD_CAT_ID);
    assert(numel(orig_norad_ids) == 1, ...
        'Input CSV mixes multiple NORAD_CAT_ID values (%d unique IDs found).', numel(orig_norad_ids));

    % 2. Deduplicate CSV Epochs & Parse Target Epoch Array (ONCE)
    [data, epochs] = deduplicate_epochs(data, opts.dedup_window_sec);
    data.EPOCH_DT  = epochs;
    n_tle = numel(epochs);

    target_times = parse_utc_datetime_array(target_epochs); % 1xN UTC datetime
    n_target = numel(target_times);

    was_sorted = issorted(target_times);
    if was_sorted
        t_sorted = target_times;
    else
        [t_sorted, sort_idx] = sort(target_times);
    end

    % 3. Bin All N Target Epochs Against Deduplicated CSV Epochs
    is_before = t_sorted < epochs(1);
    is_after  = t_sorted > epochs(end);

    if n_tle == 1
        bin           = nan(1, n_target);
        is_exact      = (t_sorted == epochs(1));
        exact_tle_idx = ones(1, n_target);
        is_interior   = false(1, n_target);
    else
        bin = discretize(t_sorted, epochs);
        in_span = ~isnan(bin);

        is_exact_left = false(1, n_target);
        is_exact_left(in_span) = (t_sorted(in_span) == epochs(bin(in_span)).');

        is_exact_last = in_span & (t_sorted == epochs(end));
        is_exact      = is_exact_left | is_exact_last;

        exact_tle_idx = zeros(1, n_target);
        exact_tle_idx(is_exact_left) = bin(is_exact_left);
        exact_tle_idx(is_exact_last) = n_tle;

        is_interior = in_span & ~is_exact;
    end

    % 4. Identify Active Intervals & Batch-Parse Only Needed TLEs (ONE tleread call)
    active_ints = unique(bin(is_interior));
    needed_tle_mask = false(1, n_tle);
    if any(is_before), needed_tle_mask(1) = true; end
    if any(is_after),  needed_tle_mask(n_tle) = true; end
    if any(is_exact),  needed_tle_mask(unique(exact_tle_idx(is_exact))) = true; end
    if ~isempty(active_ints)
        needed_tle_mask(active_ints)     = true;
        needed_tle_mask(active_ints + 1) = true;
    end

    active_tle_ids = find(needed_tle_mask);
    tle_active_arr = batch_read_tles( ...
        data.TLE_LINE1(active_tle_ids), data.TLE_LINE2(active_tle_ids), orig_norad_ids(1));

    tle_lut = zeros(1, n_tle);
    tle_lut(active_tle_ids) = 1:numel(active_tle_ids);

    % 5. Preallocate Outputs in Sorted Order
    pos_final           = zeros(3, n_target);
    vel_final           = zeros(3, n_target);
    vel_osc             = zeros(3, n_target);
    P_r_icrf            = zeros(3, 3, n_target);
    tle_age_sec         = zeros(1, n_target);
    blend_vel_corr_mag  = zeros(1, n_target);
    blending_mode       = strings(1, n_target);
    maneuver_detected   = false(1, n_target);
    unobserved_transfer = false(1, n_target);
    burn_time_ambiguous = false(1, n_target);
    post_maneuver_flag  = false(1, n_target);
    t_burn_out          = NaT(1, n_target, 'TimeZone', 'UTC');
    cdm_idx             = zeros(1, n_target);

    % 5a. Extrapolated Before First Epoch
    if any(is_before)
        idx = find(is_before);
        [r_b, v_b] = propagate_tle_teme(tle_active_arr(tle_lut(1)), t_sorted(idx));
        dt_b = seconds(t_sorted(idx) - epochs(1));
        pos_final(:, idx)   = r_b;
        vel_final(:, idx)   = v_b;
        vel_osc(:, idx)     = v_b;
        tle_age_sec(idx)    = abs(dt_b);
        P_r_icrf(:, :, idx) = propagate_cw_pos_cov_icrf(r_b, v_b, dt_b, opts);
        blending_mode(idx)  = "extrapolated_next";
    end

    % 5b. Extrapolated After Last Epoch
    if any(is_after)
        idx = find(is_after);
        [r_a, v_a] = propagate_tle_teme(tle_active_arr(tle_lut(n_tle)), t_sorted(idx));
        dt_a = seconds(t_sorted(idx) - epochs(n_tle));
        pos_final(:, idx)   = r_a;
        vel_final(:, idx)   = v_a;
        vel_osc(:, idx)     = v_a;
        tle_age_sec(idx)    = abs(dt_a);
        P_r_icrf(:, :, idx) = propagate_cw_pos_cov_icrf(r_a, v_a, dt_a, opts);
        blending_mode(idx)  = "extrapolated_prev";
    end

    % 5c. Exact Matches
    if any(is_exact)
        exact_tles = unique(exact_tle_idx(is_exact));
        for m = exact_tles
            idx = find(is_exact & (exact_tle_idx == m));
            [r_e, v_e] = propagate_tle_teme(tle_active_arr(tle_lut(m)), t_sorted(idx));
            pos_final(:, idx)   = r_e;
            vel_final(:, idx)   = v_e;
            vel_osc(:, idx)     = v_e;
            tle_age_sec(idx)    = 0;
            P_r_icrf(:, :, idx) = propagate_cw_pos_cov_icrf(r_e, v_e, zeros(1, numel(idx)), opts);
            blending_mode(idx)  = "exact";
        end
    end

    % 5d. Interior Intervals: Run CDM ONCE per Active Interval & Vectorize Blending
    n_active_ints   = numel(active_ints);
    cdm_cell        = cell(1, n_active_ints);
    maneuver_by_int = false(1, max(1, n_tle - 1));

    det_opts = opts;
    det_opts.estimate_t_burn  = true;
    det_opts.warn_on_maneuver = false;

    if n_active_ints == 0 && ~isempty(opts.progress_cb)
        opts.progress_cb(1, 1);
    end

    for c = 1:n_active_ints
        k     = active_ints(c);
        idx_k = find(is_interior & (bin == k));
        t_k   = t_sorted(idx_k);

        t1 = epochs(k);
        t2 = epochs(k + 1);
        tle_prev = tle_active_arr(tle_lut(k));
        tle_next = tle_active_arr(tle_lut(k + 1));

        cdm_k = detect_maneuver_tle_pair(tle_prev, tle_next, det_opts);
        cdm_cell{c}        = cdm_k;
        cdm_idx(idx_k)     = c;
        maneuver_by_int(k) = cdm_k.maneuver_detected;

        if k > 1 && maneuver_by_int(k - 1)
            post_maneuver_flag(idx_k) = true;
        end

        if cdm_k.maneuver_detected
            maneuver_detected(idx_k)   = true;
            t_burn_out(idx_k)          = cdm_k.t_burn;
            burn_time_ambiguous(idx_k) = cdm_k.burn_time_ambiguous;

            if cdm_k.orbits_intersect
                if opts.warn_on_maneuver
                    warning('get_expected_orbital_state:ManeuverDetected', ...
                        ['Maneuver detected [%s] between %s and %s (CDM dV = %.3f m/s, ' ...
                         'J*/J_th = %.2f, |da| = %.1f m, d_min = %.2f km). ' ...
                         'Switching at t_burn = %s.'], ...
                        cdm_k.trigger_reason, char(t1), char(t2), cdm_k.delta_v, ...
                        cdm_k.cfar_ratio, abs(cdm_k.da_terminal), ...
                        cdm_k.d_min_burn / 1e3, char(cdm_k.t_burn));
                end

                is_pre  = (t_k <= cdm_k.t_burn);
                idx_pre = idx_k(is_pre);
                idx_pst = idx_k(~is_pre);

                if ~isempty(idx_pre)
                    [rp, vp] = propagate_tle_teme(tle_prev, t_sorted(idx_pre));
                    dt_p = seconds(t_sorted(idx_pre) - t1);
                    pos_final(:, idx_pre)   = rp;
                    vel_final(:, idx_pre)   = vp;
                    vel_osc(:, idx_pre)     = vp;
                    tle_age_sec(idx_pre)    = abs(dt_p);
                    P_r_icrf(:, :, idx_pre) = propagate_cw_pos_cov_icrf(rp, vp, dt_p, opts);
                    blending_mode(idx_pre)  = "maneuver_switch_prev";
                end
                if ~isempty(idx_pst)
                    [rn, vn] = propagate_tle_teme(tle_next, t_sorted(idx_pst));
                    dt_n = seconds(t_sorted(idx_pst) - t2);
                    pos_final(:, idx_pst)       = rn;
                    vel_final(:, idx_pst)       = vn;
                    vel_osc(:, idx_pst)         = vn;
                    tle_age_sec(idx_pst)        = abs(dt_n);
                    P_r_icrf(:, :, idx_pst)     = propagate_cw_pos_cov_icrf(rn, vn, dt_n, opts);
                    post_maneuver_flag(idx_pst) = true;
                    blending_mode(idx_pst)      = "maneuver_switch_next";
                end
            else
                % Non-intersecting orbits (multi-burn or finite-burn transfer): do NOT hard-switch.
                unobserved_transfer(idx_k) = true;
                post_maneuver_flag(idx_k)  = true;

                if opts.warn_on_maneuver
                    warning('get_expected_orbital_state:UnobservedTransfer', ...
                        ['Non-intersecting maneuver [%s] between %s and %s ' ...
                         '(d_min = %.2f km > tol %.2f km). Flagged as unobserved transfer.'], ...
                        cdm_k.trigger_reason, char(t1), char(t2), ...
                        cdm_k.d_min_burn / 1e3, cdm_k.d_intersect_tol / 1e3);
                end

                [r_both, v_both] = propagate_tle_teme([tle_prev, tle_next], t_k);
                pos_prev = r_both(:, :, 1);
                vel_prev = v_both(:, :, 1);
                pos_next = r_both(:, :, 2);
                vel_next = v_both(:, :, 2);

                dt_int = seconds(t2 - t1);
                tau    = seconds(t_k - t1) / dt_int;
                w_prev = 0.5 * (1 + cos(pi * tau));
                w_next = 1 - w_prev;
                w_dot  = -(pi / (2 * dt_int)) * sin(pi * tau);

                dr_vec    = pos_prev - pos_next;
                dr_target = vecnorm(dr_vec, 2, 1);
                tle_age_sec(idx_k)        = min(abs(seconds(t_k - t1)), abs(seconds(t_k - t2)));
                blend_vel_corr_mag(idx_k) = abs(w_dot) .* dr_target;

                mee_prev = cart2mee_vec(pos_prev, vel_prev);
                mee_next = cart2mee_vec(pos_next, vel_next);
                dL = mod(mee_next(6, :) - mee_prev(6, :) + pi, 2 * pi) - pi;
                mee_next_unwrapped = [mee_next(1:5, :); mee_prev(6, :) + dL];
                mee_blend = w_prev .* mee_prev + w_next .* mee_next_unwrapped;
                mee_blend_mod = mee_blend;
                mee_blend_mod(6, :) = mod(mee_blend_mod(6, :), 2 * pi);

                [pos_k, v_osc_k] = mee2cart_vec(mee_blend_mod);
                dmee  = mee_prev - mee_next_unwrapped;
                eps_s = 1e-6;
                [r_p, ~] = mee2cart_vec(mee_blend + eps_s * dmee);
                [r_m, ~] = mee2cart_vec(mee_blend - eps_s * dmee);
                v_kin_k  = v_osc_k + w_dot .* ((r_p - r_m) / (2 * eps_s));

                pos_final(:, idx_k) = pos_k;
                vel_osc(:, idx_k)   = v_osc_k;
                if opts.kinematic_blend_vel
                    vel_final(:, idx_k) = v_kin_k;
                else
                    vel_final(:, idx_k) = v_osc_k;
                end
                blending_mode(idx_k) = "maneuver_unobserved_transfer";

                % Exact Gaussian mixture covariance: w1*P1 + w2*P2 + w1*w2*(r1 - r2)*(r1 - r2)'
                P1 = propagate_cw_pos_cov_icrf(pos_prev, vel_prev, seconds(t_k - t1), opts);
                P2 = propagate_cw_pos_cov_icrf(pos_next, vel_next, seconds(t_k - t2), opts);
                for j = 1:numel(idx_k)
                    dj = dr_vec(:, j);
                    Pj = w_prev(j) * P1(:, :, j) + w_next(j) * P2(:, :, j) + ...
                         (w_prev(j) * w_next(j)) * (dj * dj.');
                    P_r_icrf(:, :, idx_k(j)) = 0.5 * (Pj + Pj.');
                end
            end
        else
            % Unmaneuvered interval: propagate both TLEs together
            [r_both, v_both] = propagate_tle_teme([tle_prev, tle_next], t_k);
            pos_prev = r_both(:, :, 1);
            vel_prev = v_both(:, :, 1);
            pos_next = r_both(:, :, 2);
            vel_next = v_both(:, :, 2);

            dt_int = seconds(t2 - t1);
            tau    = seconds(t_k - t1) / dt_int;
            w_prev = 0.5 * (1 + cos(pi * tau));
            w_next = 1 - w_prev;
            w_dot  = -(pi / (2 * dt_int)) * sin(pi * tau);

            dr_vec    = pos_prev - pos_next;
            dr_target = vecnorm(dr_vec, 2, 1);
            cos_ang   = max(-1, min(1, dot(pos_prev, pos_next, 1) ./ ...
                            (vecnorm(pos_prev, 2, 1) .* vecnorm(pos_next, 2, 1))));
            ang_deg   = rad2deg(acos(cos_ang));

            tle_age_sec(idx_k)        = min(abs(seconds(t_k - t1)), abs(seconds(t_k - t2)));
            blend_vel_corr_mag(idx_k) = abs(w_dot) .* dr_target;

            % Strictly per-interval blending basis (prevents mid-interval mode jumps)
            use_mee_int = any((dr_target > opts.mee_blend_dr_thresh) | (ang_deg > opts.mee_blend_ang_thresh));

            if ~use_mee_int
                pos_final(:, idx_k) = w_prev .* pos_prev + w_next .* pos_next;
                v_osc_k = w_prev .* vel_prev + w_next .* vel_next;
                v_kin_k = v_osc_k + w_dot .* dr_vec;
                vel_osc(:, idx_k) = v_osc_k;
                if opts.kinematic_blend_vel
                    vel_final(:, idx_k) = v_kin_k;
                else
                    vel_final(:, idx_k) = v_osc_k;
                end
                blending_mode(idx_k) = "cosine_cartesian";
            else
                mee_prev = cart2mee_vec(pos_prev, vel_prev);
                mee_next = cart2mee_vec(pos_next, vel_next);
                dL = mod(mee_next(6, :) - mee_prev(6, :) + pi, 2 * pi) - pi;
                mee_next_unwrapped = [mee_next(1:5, :); mee_prev(6, :) + dL];
                mee_blend = w_prev .* mee_prev + w_next .* mee_next_unwrapped;
                mee_blend_mod = mee_blend;
                mee_blend_mod(6, :) = mod(mee_blend_mod(6, :), 2 * pi);

                [pos_k, v_osc_k] = mee2cart_vec(mee_blend_mod);
                dmee  = mee_prev - mee_next_unwrapped;
                eps_s = 1e-6;
                [r_p, ~] = mee2cart_vec(mee_blend + eps_s * dmee);
                [r_m, ~] = mee2cart_vec(mee_blend - eps_s * dmee);
                v_kin_k  = v_osc_k + w_dot .* ((r_p - r_m) / (2 * eps_s));

                pos_final(:, idx_k) = pos_k;
                vel_osc(:, idx_k)   = v_osc_k;
                if opts.kinematic_blend_vel
                    vel_final(:, idx_k) = v_kin_k;
                else
                    vel_final(:, idx_k) = v_osc_k;
                end
                blending_mode(idx_k) = "cosine_mee";
            end

            % Conservative convex-combination covariance bound (Jensen's inequality)
            P1 = propagate_cw_pos_cov_icrf(pos_prev, vel_prev, seconds(t_k - t1), opts);
            P2 = propagate_cw_pos_cov_icrf(pos_next, vel_next, seconds(t_k - t2), opts);
            for j = 1:numel(idx_k)
                Pj = w_prev(j) * P1(:, :, j) + w_next(j) * P2(:, :, j);
                P_r_icrf(:, :, idx_k(j)) = 0.5 * (Pj + Pj.');
            end
        end

        if ~isempty(opts.progress_cb)
            opts.progress_cb(c, n_active_ints);
        end
    end

    if n_active_ints == 0
        cdm_out = struct([]);
    else
        cdm_out = [cdm_cell{:}];
    end

    % 6. Restore Caller's Original Timestamp Ordering if Input Was Unsorted
    if ~was_sorted
        inv_idx = zeros(1, n_target);
        inv_idx(sort_idx) = 1:n_target;

        pos_final           = pos_final(:, inv_idx);
        vel_final           = vel_final(:, inv_idx);
        vel_osc             = vel_osc(:, inv_idx);
        P_r_icrf            = P_r_icrf(:, :, inv_idx);
        tle_age_sec         = tle_age_sec(inv_idx);
        blend_vel_corr_mag  = blend_vel_corr_mag(inv_idx);
        blending_mode       = blending_mode(inv_idx);
        maneuver_detected   = maneuver_detected(inv_idx);
        unobserved_transfer = unobserved_transfer(inv_idx);
        burn_time_ambiguous = burn_time_ambiguous(inv_idx);
        post_maneuver_flag  = post_maneuver_flag(inv_idx);
        t_burn_out          = t_burn_out(inv_idx);
        cdm_idx             = cdm_idx(inv_idx);
    end

    % 7. Convert Osculating States (pos_final, vel_osc) to Keplerian & Nonsingular Elements
    [a, ecc, incl, RAAN, argp, nu, truelon, arglat, lonper] = batch_ijk2keplerian(pos_final, vel_osc);
    mee_out = cart2mee_vec(pos_final, vel_osc);

    nan_tl = isnan(truelon);
    if any(nan_tl)
        truelon(nan_tl) = rad2deg(mee_out(6, nan_tl));
    end

    final_state = struct( ...
        'frame',               "ICRF", ...
        'epoch_utc',           target_times, ...
        'r_icrf',              pos_final, ...
        'v_icrf',              vel_final, ...
        'r_teme',              pos_final, ...  % backward-compatible alias
        'v_teme',              vel_final, ...  % backward-compatible alias
        'v_osc_icrf',          vel_osc, ...
        'P_r_icrf',            P_r_icrf, ...
        'tle_age_sec',         tle_age_sec, ...
        'blend_vel_corr_mag',  blend_vel_corr_mag, ...
        'a',                   a, ...
        'e',                   ecc, ...
        'i',                   incl, ...
        'RAAN',                RAAN, ...
        'omega',               argp, ...
        'true_anomaly',        nu, ...
        'truelon',             truelon, ...
        'arglat',              arglat, ...
        'lonper',              lonper, ...
        'mee',                 mee_out, ...
        'blending_mode',       blending_mode, ...
        'maneuver_detected',   maneuver_detected, ...
        'unobserved_transfer', unobserved_transfer, ...
        'burn_time_ambiguous', burn_time_ambiguous, ...
        'post_maneuver_flag',  post_maneuver_flag, ...
        't_burn',              t_burn_out, ...
        'cdm_idx',             cdm_idx, ...
        'cdm',                 cdm_out, ...
        'tle_tbl_dedup',       data);
end

%% --- Local Helper Functions ---

function opts = apply_default_opts(opts)
defaults = struct( ...
    'dedup_window_sec',        60, ...
    'mee_blend_dr_thresh',     20e3, ...
    'mee_blend_ang_thresh',    0.1, ...
    'cdm_false_alarm_rate',    1e-3, ...
    'use_cfar_thresh',         true, ...
    'cdm_detect_ratio_thresh', 3.0, ...
    'cdm_dv_thresh',           [], ...
    'cdm_min_gap_sec',         600, ...
    'da_maneuver_thresh',      [], ...
    'tle_sigma_r',             [], ...
    'tle_sigma_v',             [], ...
    'tle_sigma_a',             [], ...
    'include_j2_stm',          true, ...
    'burn_intersect_sigma',    3.0, ...
    'burn_intersect_tol',      [], ...
    'kinematic_blend_vel',     true, ...
    'warn_on_maneuver',        true, ...
    'progress_cb',             []);

fields = fieldnames(defaults);
for k = 1:numel(fields)
    f = fields{k};
    if ~isfield(opts, f)
        opts.(f) = defaults.(f);
    end
end
end

function [sig_r, sig_v, sig_a] = get_regime_cov_params(a_approx, opts)
if a_approx < 10000e3         % LEO
    def_sig_r = [200, 1500, 300];
    def_sig_v = [0.22, 0.04, 0.12];
    def_sig_a = 25;
elseif a_approx < 35000e3     % MEO / HEO
    def_sig_r = [300, 2000, 400];
    def_sig_v = [0.06, 0.03, 0.10];
    def_sig_a = 50;
else                          % GEO
    def_sig_r = [300, 2500, 500];
    def_sig_v = [0.022, 0.015, 0.03];
    def_sig_a = 80;
end

if isfield(opts, 'tle_sigma_r') && ~isempty(opts.tle_sigma_r)
    sig_r = opts.tle_sigma_r;
else
    sig_r = def_sig_r;
end
if isfield(opts, 'tle_sigma_v') && ~isempty(opts.tle_sigma_v)
    sig_v = opts.tle_sigma_v;
else
    sig_v = def_sig_v;
end
if isfield(opts, 'tle_sigma_a') && ~isempty(opts.tle_sigma_a)
    sig_a = opts.tle_sigma_a;
else
    sig_a = def_sig_a;
end

if isscalar(sig_r), sig_r = repmat(sig_r, 1, 3); end
if isscalar(sig_v), sig_v = repmat(sig_v, 1, 3); end
sig_r = sig_r(:).';
sig_v = sig_v(:).';
end

function P_arr = propagate_cw_pos_cov_icrf(r_arr, v_arr, dt_sec_arr, opts)
% Propagates energy-correlated 6x6 Hill-frame TLE covariance forward or
% backward via closed-form CW STM and rotates the 3x3 position block to ICRF.
mu = 3.986004418e14;
m  = size(r_arr, 2);
P_arr = zeros(3, 3, m);
if m == 0, return; end

r0 = r_arr(:, 1);
v0 = v_arr(:, 1);
a_approx = 1 / (2 / norm(r0) - dot(v0, v0) / mu);
if ~isfinite(a_approx) || a_approx <= 0
    a_approx = norm(r0);
end
n_orb = sqrt(mu / abs(a_approx)^3);

[sig_r, sig_v, sig_a] = get_regime_cov_params(a_approx, opts);

% Hill-frame initial covariance (delta v_I,Hill = -2*n*delta r_R + (n/2)*delta a)
P0_hill = zeros(6);
P0_hill(1,1) = sig_r(1)^2;
P0_hill(2,2) = sig_r(2)^2;
P0_hill(3,3) = sig_r(3)^2;
P0_hill(4,4) = sig_v(1)^2;
P0_hill(5,5) = (2 * n_orb * sig_r(1))^2 + (0.5 * n_orb * sig_a)^2;
P0_hill(6,6) = sig_v(3)^2;
P0_hill(1,5) = -2 * n_orb * sig_r(1)^2;
P0_hill(5,1) = P0_hill(1,5);

for j = 1:m
    nt = n_orb * dt_sec_arr(j);
    c  = cos(nt);
    s  = sin(nt);

    Phi_r = [ ...
        4 - 3 * c,      0, 0,  s / n_orb,             2 * (1 - c) / n_orb,          0; ...
        6 * (s - nt),   1, 0,  2 * (c - 1) / n_orb,   (4 * s - 3 * nt) / n_orb,     0; ...
        0,              0, c,  0,                     0,                            s / n_orb];

    rj = r_arr(:, j);
    vj = v_arr(:, j);
    r_hat = rj / norm(rj);
    h_vec = cross(rj, vj);
    c_hat = h_vec / norm(h_vec);
    i_hat = cross(c_hat, r_hat);
    Q_ric2icrf = [r_hat, i_hat, c_hat];

    P_ric = Phi_r * P0_hill * Phi_r.';
    Pj    = Q_ric2icrf * P_ric * Q_ric2icrf.';
    P_arr(:, :, j) = 0.5 * (Pj + Pj.');
end
end

function t_utc = parse_utc_datetime_array(t_in)
    if isdatetime(t_in)
        t_utc = t_in(:).';
        t_utc.TimeZone = 'UTC';
        return;
    end

    if ischar(t_in)
        if isrow(t_in)
            s = strtrim(string(t_in));
        else
            s = strtrim(string(t_in)).';
        end
    elseif isstring(t_in) || iscellstr(t_in)
        s = strtrim(string(t_in(:).'));
    else
        error('get_expected_orbital_state:InvalidEpochType', ...
            'target_epochs must be a datetime, string, char, or cellstr array.');
    end

    assert(~isempty(s), 'target_epochs cannot be empty.');

    % Fast vectorized path 1: unzoned Space-Track ISO-8601 strings
    try
        t_utc = datetime(s, 'TimeZone', 'UTC');
        return;
    catch
    end

    % Fast vectorized path 2: uniform 'Z'-suffixed ISO-8601 strings
    if all(endsWith(s, "Z", 'IgnoreCase', true))
        try
            s_no_z = extractBefore(s, strlength(s));
            t_utc = datetime(s_no_z, 'TimeZone', 'UTC');
            return;
        catch
        end
    end

    % General fallback: mixed formats or explicit +/-HH:MM offsets
    n = numel(s);
    t_utc = NaT(1, n, 'TimeZone', 'UTC');
    for k = 1:n
        t_utc(k) = parse_single_utc_string(s(k));
    end
end

function t_utc = parse_single_utc_string(s)
    try
        t_utc = datetime(s, 'TimeZone', 'UTC');
        return;
    catch
    end

    if endsWith(s, "Z", 'IgnoreCase', true)
        s_no_z = extractBefore(s, strlength(s));
        t_utc = datetime(s_no_z, 'TimeZone', 'UTC');
        return;
    end

    tok = regexp(char(s), ...
        '^(?<date>\d{4}-\d{2}-\d{2})(?<sep>[T ])(?<time>\d{2}:\d{2}:\d{2})(?<frac>\.\d+)?(?<off>[+-]\d{2}:?\d{2})$', ...
        'names', 'once');
    if ~isempty(tok)
        if strcmp(tok.sep, 'T')
            fmt = "uuuu-MM-dd'T'HH:mm:ss";
        else
            fmt = "uuuu-MM-dd HH:mm:ss";
        end
        if ~isempty(tok.frac)
            n_frac = numel(tok.frac) - 1;
            fmt = fmt + "." + string(repmat('S', 1, n_frac));
        end
        if contains(tok.off, ':')
            fmt = fmt + "XXX";
        else
            fmt = fmt + "Z";
        end
        t_utc = datetime(s, 'InputFormat', char(fmt), 'TimeZone', 'UTC');
        return;
    end

    error('get_expected_orbital_state:InvalidEpochFormat', ...
        'Could not parse epoch string "%s" as UTC datetime.', s);
end

function [data_clean, epochs_clean] = deduplicate_epochs(data, window_sec)
    epochs_raw = datetime(data.EPOCH, 'TimeZone', 'UTC');

    has_creation = ismember('CREATION_DATE', data.Properties.VariableNames);
    has_gpid     = ismember('GP_ID', data.Properties.VariableNames);

    if has_creation
        creation_dt = datetime(data.CREATION_DATE, 'TimeZone', 'UTC');
    else
        creation_dt = epochs_raw;
    end

    if has_gpid
        gp_id = double(data.GP_ID);
    else
        gp_id = (1:height(data)).';
    end

    sort_tbl = table(epochs_raw, creation_dt, gp_id);
    [~, order] = sortrows(sort_tbl, {'epochs_raw', 'creation_dt', 'gp_id'});
    data = data(order, :);
    epochs_sorted   = epochs_raw(order);
    creation_sorted = creation_dt(order);
    gp_id_sorted    = gp_id(order);

    n = numel(epochs_sorted);
    keep_idx = zeros(n, 1);
    count = 0;
    i = 1;
    while i <= n
        j = i;
        while j < n && seconds(epochs_sorted(j + 1) - epochs_sorted(i)) <= window_sec
            j = j + 1;
        end
        cluster = i:j;
        [~, best_rel] = sortrows(table(creation_sorted(cluster), gp_id_sorted(cluster)));
        count = count + 1;
        keep_idx(count) = cluster(best_rel(end));
        i = j + 1;
    end

    keep_idx = keep_idx(1:count);
    data_clean   = data(keep_idx, :);
    epochs_clean = epochs_sorted(keep_idx);
end

function tle_arr = batch_read_tles(lines1, lines2, orig_norad_id)
    % Parse K TLEs of the same satellite in ONE tleread call by assigning
    % temporary unique 5-digit catalog IDs (tleread otherwise keeps only the
    % latest epoch per catalog ID), then restoring the original NORAD ID.
    k_cnt = numel(lines1);
    lines1 = strtrim(string(lines1(:)));
    lines2 = strtrim(string(lines2(:)));

    if k_cnt == 1
        tle_arr = read_single_tle(lines1(1), lines2(1));
        return;
    end

    if k_cnt <= 99999
        try
            temp_file = [tempname, '.tle'];
            cleanup_obj = onCleanup(@() delete_if_exists(temp_file)); %#ok<NASGU>

            fid = fopen(temp_file, 'w');
            assert(fid ~= -1, 'Failed to create temporary batch TLE file.');
            for k = 1:k_cnt
                id_str = sprintf('%05d', k);
                fprintf(fid, '%s\n%s\n', ...
                    replace_tle_norad_local(lines1(k), id_str), ...
                    replace_tle_norad_local(lines2(k), id_str));
            end
            fclose(fid);

            tle_arr = tleread(temp_file);
            assert(numel(tle_arr) == k_cnt, 'Unexpected struct count from batched tleread.');

            % Order strictly by temporary ID 1..k_cnt and restore original catalog number
            [~, ord] = sort([tle_arr.SatelliteCatalogNumber]);
            tle_arr  = tle_arr(ord);
            orig_cast = cast(orig_norad_id, class(tle_arr(1).SatelliteCatalogNumber));
            [tle_arr.SatelliteCatalogNumber] = deal(orig_cast);
            tle_arr = tle_arr(:).';
            return;
        catch
        end
    end

    % Safe fallback: read one TLE at a time
    first_tle = read_single_tle(lines1(1), lines2(1));
    tle_arr   = repmat(first_tle, 1, k_cnt);
    for k = 2:k_cnt
        tle_arr(k) = read_single_tle(lines1(k), lines2(k));
    end
end

function tle_s = read_single_tle(line1, line2)
    temp_file = [tempname, '.tle'];
    cleanup_obj = onCleanup(@() delete_if_exists(temp_file)); %#ok<NASGU>
    fid = fopen(temp_file, 'w');
    assert(fid ~= -1, 'Failed to create temporary TLE file.');
    fprintf(fid, '%s\n%s\n', line1, line2);
    fclose(fid);
    tle_s = tleread(temp_file);
end

function out_line = replace_tle_norad_local(line_str, new_id_5char)
    c = char(line_str);
    c(3:7) = new_id_5char;
    chk = 0;
    for k = 1:68
        if c(k) >= '0' && c(k) <= '9'
            chk = chk + (c(k) - '0');
        elseif c(k) == '-'
            chk = chk + 1;
        end
    end
    c(69) = char('0' + mod(chk, 10));
    out_line = string(c);
end

function delete_if_exists(filepath)
    if isfile(filepath)
        delete(filepath);
    end
end

function [a, ecc, incl, RAAN, argp, nu, truelon, arglat, lonper] = batch_ijk2keplerian(r, v)
    n = size(r, 2);
    try
        % Vectorized call (Aerospace Toolbox R2025a+)
        [a, ecc, incl, RAAN, argp, nu, truelon, arglat, lonper] = ijk2keplerian(r, v);
        if numel(a) == n
            a = a(:).'; ecc = ecc(:).'; incl = incl(:).';
            RAAN = RAAN(:).'; argp = argp(:).'; nu = nu(:).';
            truelon = truelon(:).'; arglat = arglat(:).'; lonper = lonper(:).';
            return;
        end
    catch
    end

    % Pre-R2025a fallback
    a       = zeros(1, n); ecc    = zeros(1, n); incl   = zeros(1, n);
    RAAN    = zeros(1, n); argp   = zeros(1, n); nu     = zeros(1, n);
    truelon = zeros(1, n); arglat = zeros(1, n); lonper = zeros(1, n);
    for k = 1:n
        [a(k), ecc(k), incl(k), RAAN(k), argp(k), nu(k), ...
         truelon(k), arglat(k), lonper(k)] = ijk2keplerian(r(:, k), v(:, k));
    end
end

function mee = cart2mee_vec(r, v)
    % Vectorized Walker, Ireland & Owens (1985) Cartesian (3xN) -> MEE (6xN)
    mu = 3.986004418e14;
    rmag  = vecnorm(r, 2, 1);
    h_vec = cross(r, v, 1);
    hmag  = vecnorm(h_vec, 2, 1);
    p     = (hmag.^2) / mu;

    r_hat = r ./ rmag;
    h_hat = h_vec ./ hmag;

    denom = 1 + h_hat(3, :);
    assert(all(abs(denom) > 1e-12), ...
        'Retrograde equatorial orbit (i = 180 deg) is singular in posigrade MEE.');
    h = -h_hat(2, :) ./ denom;
    k =  h_hat(1, :) ./ denom;

    s2    = 1 + h.^2 + k.^2;
    f_hat = [1 - k.^2 + h.^2; 2 .* h .* k; -2 .* k] ./ s2;
    g_hat = [2 .* h .* k; 1 + k.^2 - h.^2;  2 .* h] ./ s2;

    e_vec = cross(v, h_vec, 1) / mu - r_hat;
    f     = dot(e_vec, f_hat, 1);
    g     = dot(e_vec, g_hat, 1);
    L     = mod(atan2(dot(r_hat, g_hat, 1), dot(r_hat, f_hat, 1)), 2 * pi);

    mee = [p; f; g; h; k; L];
end

function [r, v] = mee2cart_vec(mee)
    % Vectorized MEE (6xN) -> Cartesian (3xN)
    mu = 3.986004418e14;
    p = mee(1, :); f = mee(2, :); g = mee(3, :);
    h = mee(4, :); k = mee(5, :); L = mee(6, :);

    cL = cos(L); sL = sin(L);
    w  = 1 + f .* cL + g .* sL;
    rmag   = p ./ w;
    alpha2 = h.^2 - k.^2;
    s2     = 1 + h.^2 + k.^2;

    r = (rmag ./ s2) .* [ ...
        cL + alpha2 .* cL + 2 .* h .* k .* sL; ...
        sL - alpha2 .* sL + 2 .* h .* k .* cL; ...
        2 .* (h .* sL - k .* cL)];

    v = (-1 ./ s2) .* sqrt(mu ./ p) .* [ ...
        sL + alpha2 .* sL - 2 .* h .* k .* cL + g - 2 .* f .* h .* k + alpha2 .* g; ...
        -cL + alpha2 .* cL + 2 .* h .* k .* sL - f + 2 .* g .* h .* k + alpha2 .* f; ...
        -2 .* (h .* cL + k .* sL + f .* h + g .* k)];
end