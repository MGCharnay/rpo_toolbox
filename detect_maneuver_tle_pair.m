function res = detect_maneuver_tle_pair(tle1, tle2, opts)
% DETECT_MANEUVER_TLE_PAIR Detect whether a maneuver occurred between two TLEs.
%
%   res = detect_maneuver_tle_pair(tle1, tle2)
%   res = detect_maneuver_tle_pair(tle1, tle2, opts)

    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = apply_detector_defaults(opts);

    assert(opts.cdm_false_alarm_rate > 0 && opts.cdm_false_alarm_rate < 1, ...
        'opts.cdm_false_alarm_rate must lie strictly inside (0, 1).');

    mu = 3.986004418e14; % m^3/s^2
    Re = 6378137.0;      % m
    J2 = 1.08262668e-3;

    % 1. Parse TLEs & evaluate each at its own epoch in ICRF
    [r1_0, v1_0, tle1_s] = propagate_tle_teme(tle1);
    [r2_0, v2_0, tle2_s] = propagate_tle_teme(tle2);

    assert(tle1_s.SatelliteCatalogNumber == tle2_s.SatelliteCatalogNumber, ...
        'TLE catalog numbers do not match (%d vs %d). Cannot check maneuver across different objects.', ...
        tle1_s.SatelliteCatalogNumber, tle2_s.SatelliteCatalogNumber);

    t1 = ensure_utc(tle1_s.Epoch);
    t2 = ensure_utc(tle2_s.Epoch);

    inputs_swapped = false;
    if t2 < t1
        [tle1_s, tle2_s] = deal(tle2_s, tle1_s);
        [t1, t2]         = deal(t2, t1);
        [r1_0, r2_0]     = deal(r2_0, r1_0);
        [v1_0, v2_0]     = deal(v2_0, v1_0);
        inputs_swapped   = true;
    end

    dt_sec = seconds(t2 - t1);

    % 2. Short-gap guard (prevents revision-noise false alarms when dt is minutes)
    if dt_sec < opts.cdm_min_gap_sec
        [r1_end, v1_end] = propagate_tle_teme(tle1_s, t2);
        a1 = 1 / (2 / norm(r1_end) - dot(v1_end, v1_end) / mu);
        a2 = 1 / (2 / norm(r2_0)   - dot(v2_0, v2_0)     / mu);
        res = pack_result(tle1_s.SatelliteCatalogNumber, t1, t2, inputs_swapped, ...
            false, "short_gap_skipped", NaT('TimeZone', 'UTC'), ...
            NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
            norm(r2_0 - r1_end), a2 - a1, NaT('TimeZone', 'UTC'), [t1, t2], ...
            NaN, NaN, false, 0, false, NaT(1, 2, 'TimeZone', 'UTC'));
        return;
    end

    % 3. Eccentricity-aware orbital scale & adaptive grid
    r1_mag   = norm(r1_0);
    a_approx = 1 / (2 / r1_mag - dot(v1_0, v1_0) / mu);
    e_vec    = cross(v1_0, cross(r1_0, v1_0)) / mu - r1_0 / r1_mag;
    e_approx = norm(e_vec);

    if isfinite(a_approx) && a_approx > 0
        LU = a_approx;
    else
        LU       = r1_mag;
        a_approx = r1_mag;
    end
    TU     = sqrt(LU^3 / mu);
    VU     = LU / TU;
    AU     = LU / TU^2;
    T_orb  = 2 * pi * TU;
    n_revs = dt_sec / T_orb;

    pts_per_rev = ceil(36 * sqrt((1 + e_approx) / max(1 - e_approx, 0.05)^3));
    n_grid = max(61, min(8001, ceil(pts_per_rev * n_revs) + 1));
    t_grid = linspace(t1, t2, n_grid);

    % 4. Propagate SGP4/SDP4 forward reference trajectory in ICRF
    [r_ref_grid, v_ref_grid] = propagate_tle_teme(tle1_s, t_grid);
    r_ref_end = r_ref_grid(:, end);
    v_ref_end = v_ref_grid(:, end);

    dx_f = [r2_0 - r_ref_end; v2_0 - v_ref_end];
    dr_terminal = norm(dx_f(1:3));

    a_ref_t2 = 1 / (2 / norm(r_ref_end) - dot(v_ref_end, v_ref_end) / mu);
    a_act_t2 = 1 / (2 / norm(r2_0)      - dot(v2_0, v2_0)           / mu);
    da_terminal = a_act_t2 - a_ref_t2;

    % 5. Regime-dependent RIC 1-sigma TLE uncertainties & physical thresholds
    if a_approx < 10000e3         % LEO
        def_sig_r     = [200, 1500, 300];
        def_sig_v     = [0.22, 0.04, 0.12]; % Hill [vR, vI_unused, vC]
        def_sig_a     = 25;
        def_dv_thresh = 0.10;
        def_da_thresh = 1000;
    elseif a_approx < 35000e3     % MEO / HEO
        def_sig_r     = [300, 2000, 400];
        def_sig_v     = [0.06, 0.03, 0.10];
        def_sig_a     = 50;
        def_dv_thresh = 0.08;
        def_da_thresh = 800;
    else                          % GEO
        def_sig_r     = [300, 2500, 500];
        def_sig_v     = [0.022, 0.015, 0.03];
        def_sig_a     = 80;
        def_dv_thresh = 0.05;
        def_da_thresh = 500;
    end

    sig_r     = ifelse_empty(opts.tle_sigma_r,        def_sig_r);
    sig_v     = ifelse_empty(opts.tle_sigma_v,        def_sig_v);
    sig_a     = ifelse_empty(opts.tle_sigma_a,        def_sig_a);
    dv_thresh = ifelse_empty(opts.cdm_dv_thresh,      def_dv_thresh);
    da_thresh = ifelse_empty(opts.da_maneuver_thresh, def_da_thresh);

    if isscalar(sig_r), sig_r = repmat(sig_r, 1, 3); end
    if isscalar(sig_v), sig_v = repmat(sig_v, 1, 3); end
    sig_r = sig_r(:).';
    sig_v = sig_v(:).';

    d_intersect_tol = ifelse_empty(opts.burn_intersect_tol, ...
        opts.burn_intersect_sigma * sqrt(2) * norm(sig_r));

    % 6. Ultra-long multi-week gap guard (>110 revs)
    if n_revs > 110
        warning('detect_maneuver_tle_pair:LongMultiRevGap', ...
            'Gap spans %.1f orbits; skipping linearized CDM and using dr / da thresholds.', n_revs);
        res = fallback_dr_da_result(tle1_s, tle2_s, t1, t2, inputs_swapped, t_grid, ...
            dr_terminal, da_terminal, sig_r, da_thresh, d_intersect_tol, "long_gap", opts);
        maybe_warn(res, opts);
        return;
    end

    % 7. Canonical 6x6 STM + Lyapunov Gramian integration (with optional J2 gradient)
    tau_grid   = seconds(t_grid - t1).' / TU;
    r_hat_grid = r_ref_grid / LU;
    dx_f_hat   = [dx_f(1:3) / LU; dx_f(4:6) / VU];
    if opts.include_j2_stm
        c_j2 = 1.5 * J2 * (Re / LU)^2;
    else
        c_j2 = 0;
    end

    F_r = griddedInterpolant(tau_grid, r_hat_grid.', 'spline', 'nearest');
    ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
    y0 = [reshape(eye(6), [], 1); zeros(36, 1)];

    sol = ode45(@(tau, y) stm_gramian_j2_ode(tau, y, F_r, c_j2), ...
        [tau_grid(1), tau_grid(end)], y0, ode_opts);

    Y_all      = deval(sol, tau_grid);
    Phi_xx_all = reshape(Y_all(1:36, :), 6, 6, []);
    Phi_xx_f   = Phi_xx_all(:, :, end);
    Wc_hat     = reshape(Y_all(37:72, end), 6, 6);
    Wc_hat     = 0.5 * (Wc_hat + Wc_hat.');

    % Cholesky factorization + graceful ill-conditioning fallback
    [L, flag] = chol(Wc_hat, 'lower');
    if flag ~= 0 || rcond(L) < 1e-7
        warning('detect_maneuver_tle_pair:IllConditionedGramian', ...
            'Wc_hat ill-conditioned over %.1f revs; falling back to dr/da thresholds.', n_revs);
        res = fallback_dr_da_result(tle1_s, tle2_s, t1, t2, inputs_swapped, t_grid, ...
            dr_terminal, da_terminal, sig_r, da_thresh, d_intersect_tol, "illcond", opts);
        maybe_warn(res, opts);
        return;
    end

    % Exact minimum-energy cost & zero-inversion symplectic adjoint recovery
    z      = L \ dx_f_hat;
    J_hat  = 0.5 * dot(z, z);
    pf_hat = -(L.' \ z);
    p0_hat = Phi_xx_f.' * pf_hat;

    J_star = J_hat * (AU^2 * TU);
    d_c    = sqrt(2 * J_star);

    % Symplectic identity Phi_pp(tau) = -J*Phi_xx(tau)*J holds for conservative
    % gravity (d(a)/d(v) == 0). Revert to Phi_xx \ ... if drag is ever added to A.
    Jmat = [zeros(3), eye(3); -eye(3), zeros(3)];
    u_mag_hat = zeros(n_grid, 1);
    for k = 1:n_grid
        pk = (-Jmat * Phi_xx_all(:, :, k) * Jmat) * p0_hat;
        u_mag_hat(k) = norm(pk(4:6));
    end
    delta_v = trapz(tau_grid, u_mag_hat) * VU;
    [~, idx_peak] = max(u_mag_hat);
    t_peak_u = t_grid(idx_peak);

    % 8. Correlated RIC/[a,f,g,h,k,L] TLE Covariance + Scale-Invariant Satterthwaite-Welch CFAR
    S = diag([ones(1, 3) / LU, ones(1, 3) / VU]);
    P1_hat   = S * build_ric_cov(r1_0, v1_0, sig_r, sig_v, sig_a, mu) * S;
    P2_hat   = S * build_ric_cov(r_ref_end, v_ref_end, sig_r, sig_v, sig_a, mu) * S;
    P_dx_hat = Phi_xx_f * P1_hat * Phi_xx_f.' + P2_hat;
    P_dx_hat = 0.5 * (P_dx_hat + P_dx_hat.');

    Msym = L \ (P_dx_hat / L.');
    Msym = 0.5 * (Msym + Msym.');
    tr1  = trace(Msym);
    if tr1 > realmin
        M_norm = Msym / tr1;               % scale-invariant: avoids canonical tr2 < eps underflow
        r2     = sum(M_norm(:).^2);        % guaranteed in [1/6, 1]
        k_eff  = min(6, max(1, 1 / r2));   % effective DOF in [1, 6]
        c_sc   = tr1 * r2;
    else
        k_eff  = 1;
        c_sc   = realmin;
    end

    J_det        = 0.5 * tr1 * (AU^2 * TU);
    detect_ratio = J_star / max(J_det, realmin);
    J_thresh_hat = c_sc * gammaincinv(opts.cdm_false_alarm_rate, k_eff / 2, 'upper');
    J_thresh     = J_thresh_hat * (AU^2 * TU);
    cfar_ratio   = J_star / max(J_thresh, realmin);

    if opts.use_cfar_thresh
        cdm_hit = (J_star > J_thresh) && (delta_v > dv_thresh);
    else
        cdm_hit = (detect_ratio > opts.cdm_detect_ratio_thresh) && (delta_v > dv_thresh);
    end
    da_hit = abs(da_terminal) > da_thresh;
    maneuver_detected = cdm_hit || da_hit;

    if cdm_hit && da_hit
        trigger_reason = "cdm_and_da";
    elseif cdm_hit
        trigger_reason = "cdm";
    elseif da_hit
        trigger_reason = "da_jump";
    else
        trigger_reason = "none";
    end

    % 9. Isolate burn epoch & test orbit intersection when maneuver is detected
    t_burn              = NaT('TimeZone', 'UTC');
    d_min_burn          = NaN;
    n_cands             = 0;
    t_cand_range        = NaT(1, 2, 'TimeZone', 'UTC');
    orbits_intersect    = false;
    burn_time_ambiguous = false;

    if maneuver_detected && opts.estimate_t_burn
        [t_burn, d_min_burn, n_cands, t_cand_range] = ...
            find_min_distance_burn_time(tle1_s, tle2_s, t1, t2, t_grid, t_peak_u);
        orbits_intersect    = isfinite(d_min_burn) && (d_min_burn <= d_intersect_tol);
        burn_time_ambiguous = (n_cands > 1);
    end

    res = pack_result(tle1_s.SatelliteCatalogNumber, t1, t2, inputs_swapped, ...
        maneuver_detected, trigger_reason, t_burn, ...
        J_star, d_c, delta_v, J_det, detect_ratio, J_thresh, cfar_ratio, k_eff, ...
        dr_terminal, da_terminal, t_peak_u, t_grid, ...
        d_min_burn, d_intersect_tol, orbits_intersect, n_cands, burn_time_ambiguous, t_cand_range);
    maybe_warn(res, opts);
end

%% --- Local Helpers ---

function opts = apply_detector_defaults(opts)
defaults = struct( ...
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
    'estimate_t_burn',         true, ...
    'warn_on_maneuver',        false);

fields = fieldnames(defaults);
for k = 1:numel(fields)
    f = fields{k};
    if ~isfield(opts, f)
        opts.(f) = defaults.(f);
    end
end
end

function t_utc = ensure_utc(t_dt)
    t_utc = t_dt;
    t_utc.TimeZone = 'UTC';
end

function res = pack_result(norad_id, t1, t2, inputs_swapped, maneuver_detected, ...
    trigger_reason, t_burn, J_star, d_c, delta_v, J_det, detect_ratio, ...
    J_thresh, cfar_ratio, k_eff, dr_terminal, da_terminal, t_peak_u, t_grid, ...
    d_min_burn, d_intersect_tol, orbits_intersect, n_burn_candidates, ...
    burn_time_ambiguous, t_cand_range)
res = struct( ...
    'norad_id',            norad_id, ...
    't1',                  t1, ...
    't2',                  t2, ...
    'inputs_swapped',      inputs_swapped, ...
    'maneuver_detected',   maneuver_detected, ...
    'trigger_reason',      trigger_reason, ...
    't_burn',              t_burn, ...
    'J_star',              J_star, ...
    'd_c',                 d_c, ...
    'delta_v',             delta_v, ...
    'J_det',               J_det, ...
    'detect_ratio',        detect_ratio, ...
    'J_thresh',            J_thresh, ...
    'cfar_ratio',          cfar_ratio, ...
    'k_eff',               k_eff, ...
    'dr_terminal',         dr_terminal, ...
    'da_terminal',         da_terminal, ...
    't_peak_u',            t_peak_u, ...
    't_grid',              t_grid, ...
    'd_min_burn',          d_min_burn, ...
    'd_intersect_tol',     d_intersect_tol, ...
    'orbits_intersect',    orbits_intersect, ...
    'n_burn_candidates',   n_burn_candidates, ...
    'burn_time_ambiguous', burn_time_ambiguous, ...
    't_cand_range',        t_cand_range);
end

function maybe_warn(res, opts)
if res.maneuver_detected && opts.warn_on_maneuver
    warning('detect_maneuver_tle_pair:ManeuverDetected', ...
        ['Maneuver detected [%s] for NORAD %d between %s and %s ' ...
        '(CDM dV = %.3f m/s, J*/J_th = %.2f, |da| = %.1f m, dr = %.2f km, ' ...
        't_burn = %s, d_min = %.2f km, intersect = %d).'], ...
        res.trigger_reason, res.norad_id, char(res.t1), char(res.t2), ...
        res.delta_v, res.cfar_ratio, abs(res.da_terminal), ...
        res.dr_terminal / 1e3, char(res.t_burn), res.d_min_burn / 1e3, ...
        res.orbits_intersect);
end
end

function dydt = stm_gramian_j2_ode(tau, y, F_r, c_j2)
% Integrates 6x6 STM Phi_xx and 6x6 symmetric controllability Gramian Wc
% under two-body + optional J2 gravity gradient in canonical units.
Phi_xx = reshape(y(1:36), 6, 6);
Wc     = reshape(y(37:72), 6, 6);

r   = F_r(tau).';
rm  = norm(r);
r_u = r / rm;
G   = (3 * (r_u * r_u.') - eye(3)) / rm^3;

if c_j2 > 0
    u  = r_u(3);
    e3 = [0; 0; 1];
    G_j2 = (c_j2 / rm^5) * ( ...
        (5 * u^2 - 1) * eye(3) ...
        - 2 * (e3 * e3.') ...
        + (5 - 35 * u^2) * (r_u * r_u.') ...
        + 10 * u * (r_u * e3.' + e3 * r_u.'));
    G = G + G_j2;
end

A   = [zeros(3), eye(3); G, zeros(3)];
BBT = [zeros(3), zeros(3); zeros(3), eye(3)];

dPhi_xx = A * Phi_xx;
dWc     = A * Wc + Wc * A.' + BBT;

dydt = [reshape(dPhi_xx, [], 1); reshape(dWc, [], 1)];
end

function P = build_ric_cov(r, v, sig_r, sig_v, sig_a, mu)
% Energy- and Transport-Theorem-correlated 6x6 inertial covariance:
%   - Circular/near-circular (e <= 0.1): closed-form (1,5) + (2,4) RIC coupling
%   - Eccentric (0.1 < e < 0.98): [a, f, g, h, k, L] diagonal covariance mapped
%     via central-difference Jacobian (preserves Var(a) = sig_a^2 exactly)
r = r(:);
v = v(:);
if isscalar(sig_r), sig_r = repmat(sig_r, 1, 3); end
if isscalar(sig_v), sig_v = repmat(sig_v, 1, 3); end
sig_r = sig_r(:).';
sig_v = sig_v(:).';

rm = norm(r);
a  = 1 / (2 / rm - dot(v, v) / mu);
if ~isfinite(a) || a <= 0
    a = rm;
end
n = sqrt(mu / abs(a)^3);

e_vec    = cross(v, cross(r, v)) / mu - r / rm;
e_approx = norm(e_vec);

r_hat = r / rm;
h_vec = cross(r, v);
c_hat = h_vec / norm(h_vec);
i_hat = cross(c_hat, r_hat);
Q     = [r_hat, i_hat, c_hat];

if e_approx <= 0.1 || e_approx >= 0.98 || (1 + c_hat(3)) < 1e-6
    P_ric = zeros(6);
    P_ric(1,1) = sig_r(1)^2;
    P_ric(2,2) = sig_r(2)^2;
    P_ric(3,3) = sig_r(3)^2;
    P_ric(4,4) = sig_v(1)^2 + (n * sig_r(2))^2;
    P_ric(5,5) = (n * sig_r(1))^2 + (0.5 * n * sig_a)^2;
    P_ric(6,6) = sig_v(3)^2;

    P_ric(1,5) = -n * sig_r(1)^2;
    P_ric(5,1) = P_ric(1,5);
    P_ric(2,4) = -n * sig_r(2)^2;
    P_ric(4,2) = P_ric(2,4);

    T = blkdiag(Q, Q);
    P = T * P_ric * T.';
else
    mee0   = cart2mee_single(r, v, mu);
    afg0   = [a; mee0(2); mee0(3); mee0(4); mee0(5); mee0(6)];
    s2_0   = 1 + mee0(4)^2 + mee0(5)^2;
    sig_e  = sig_r(1) / a;
    sig_hk = 0.5 * s2_0 * sig_r(3) / a;
    sig_L  = sig_r(2) / a;
    P_afg  = diag([sig_a, sig_e, sig_e, sig_hk, sig_hk, sig_L].^2);

    step  = [max(1.0, 1e-6 * a); 1e-7; 1e-7; 1e-7; 1e-7; 1e-7];
    J_afg = zeros(6, 6);
    for j = 1:6
        da_vec    = zeros(6, 1);
        da_vec(j) = step(j);
        ap = afg0 + da_vec;
        am = afg0 - da_vec;
        mee_p = [ap(1) * (1 - ap(2)^2 - ap(3)^2); ap(2:6)];
        mee_m = [am(1) * (1 - am(2)^2 - am(3)^2); am(2:6)];
        [rp, vp]  = mee2cart_single(mee_p, mu);
        [rm_, vm] = mee2cart_single(mee_m, mu);
        J_afg(:, j) = ([rp; vp] - [rm_; vm]) / (2 * step(j));
    end
    P = J_afg * P_afg * J_afg.';
end

P = 0.5 * (P + P.');
end

function mee = cart2mee_single(r, v, mu)
rmag  = norm(r);
h_vec = cross(r, v);
hmag  = norm(h_vec);
p     = (hmag^2) / mu;

r_hat = r / rmag;
h_hat = h_vec / hmag;
denom = 1 + h_hat(3);
h     = -h_hat(2) / denom;
k     =  h_hat(1) / denom;

s2    = 1 + h^2 + k^2;
f_hat = [1 - k^2 + h^2; 2 * h * k; -2 * k] / s2;
g_hat = [2 * h * k; 1 + k^2 - h^2;  2 * h] / s2;

e_vec = cross(v, h_vec) / mu - r_hat;
f     = dot(e_vec, f_hat);
g     = dot(e_vec, g_hat);
L     = mod(atan2(dot(r_hat, g_hat), dot(r_hat, f_hat)), 2 * pi);

mee   = [p; f; g; h; k; L];
end

function [r, v] = mee2cart_single(mee, mu)
p = mee(1); f = mee(2); g = mee(3);
h = mee(4); k = mee(5); L = mee(6);

cL = cos(L); sL = sin(L);
w  = 1 + f * cL + g * sL;
rmag   = p / w;
alpha2 = h^2 - k^2;
s2     = 1 + h^2 + k^2;

r = (rmag / s2) * [ ...
    cL + alpha2 * cL + 2 * h * k * sL; ...
    sL - alpha2 * sL + 2 * h * k * cL; ...
    2 * (h * sL - k * cL)];

v = (-1 / s2) * sqrt(mu / p) * [ ...
    sL + alpha2 * sL - 2 * h * k * cL + g - 2 * f * h * k + alpha2 * g; ...
    -cL + alpha2 * cL + 2 * h * k * sL - f + 2 * g * h * k + alpha2 * f; ...
    -2 * (h * cL + k * sL + f * h + g * k)];
end

function res = fallback_dr_da_result(tle1_s, tle2_s, t1, t2, inputs_swapped, t_grid, ...
    dr_terminal, da_terminal, sig_r, da_thresh, d_intersect_tol, prefix, opts)
da_hit = abs(da_terminal) > da_thresh;
dr_hit = dr_terminal > 20 * max(sig_r);
maneuver_detected = da_hit || dr_hit;

if da_hit && dr_hit
    trigger_reason = prefix + "_da_and_dr";
elseif da_hit
    trigger_reason = prefix + "_da";
elseif dr_hit
    trigger_reason = prefix + "_dr";
else
    trigger_reason = "none";
end

t_burn              = NaT('TimeZone', 'UTC');
d_min_burn          = NaN;
n_cands             = 0;
t_cand_range        = NaT(1, 2, 'TimeZone', 'UTC');
orbits_intersect    = false;
burn_time_ambiguous = false;

if maneuver_detected && opts.estimate_t_burn
    [t_burn, d_min_burn, n_cands, t_cand_range] = ...
        find_min_distance_burn_time(tle1_s, tle2_s, t1, t2, t_grid, NaT('TimeZone', 'UTC'));
    orbits_intersect    = isfinite(d_min_burn) && (d_min_burn <= d_intersect_tol);
    burn_time_ambiguous = (n_cands > 1);
end

res = pack_result(tle1_s.SatelliteCatalogNumber, t1, t2, inputs_swapped, ...
    maneuver_detected, trigger_reason, t_burn, ...
    NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
    dr_terminal, da_terminal, NaT('TimeZone', 'UTC'), t_grid, ...
    d_min_burn, d_intersect_tol, orbits_intersect, n_cands, burn_time_ambiguous, t_cand_range);
end

function [t_burn, d_min_burn, n_cands, t_cand_range] = find_min_distance_burn_time( ...
    tle_prev, tle_next, t1, t2, t_grid, t_peak_u)
% Rotation-invariant Euclidean distance evaluated directly in ICRF ('inertial')
r_prev_grid = propagate_tle_icrf_pos(tle_prev, t_grid);
r_next_grid = propagate_tle_icrf_pos(tle_next, t_grid);
dist_grid   = vecnorm(r_prev_grid - r_next_grid, 2, 1);

[d_min, idx_global] = min(dist_grid);

if numel(dist_grid) >= 3
    is_loc = (dist_grid(2:end-1) <= dist_grid(1:end-2)) & ...
        (dist_grid(2:end-1) <= dist_grid(3:end));
    loc_idx = find(is_loc) + 1;
else
    loc_idx = idx_global;
end
% Always keep the true global minimum even if it lies at t1 or t2
loc_idx = unique([loc_idx, idx_global]);

d_tol = max(1.5 * d_min, d_min + 1000);
cand_idx = loc_idx(dist_grid(loc_idx) <= d_tol);
if isempty(cand_idx)
    cand_idx = idx_global;
end

n_cands      = numel(cand_idx);
t_cand_range = [min(t_grid(cand_idx)), max(t_grid(cand_idx))];

if n_cands > 1 && nargin >= 6 && ~isnat(t_peak_u)
    [~, best_k] = min(abs(seconds(t_grid(cand_idx) - t_peak_u)));
    idx_min = cand_idx(best_k);
else
    [~, best_k] = min(dist_grid(cand_idx));
    idx_min = cand_idx(best_k);
end

i_lo = max(1, idx_min - 1);
i_hi = min(numel(t_grid), idx_min + 1);
s_lo = seconds(t_grid(i_lo) - t1);
s_hi = seconds(t_grid(i_hi) - t1);

if s_hi > s_lo
    [s_opt, d_min_burn] = fminbnd(@(s) pair_distance(tle_prev, tle_next, t1 + seconds(s)), ...
        s_lo, s_hi, optimset('TolX', 1.0));
    t_burn = t1 + seconds(s_opt);
    if dist_grid(idx_min) < d_min_burn
        d_min_burn = dist_grid(idx_min);
        t_burn     = t_grid(idx_min);
    end
else
    t_burn     = t_grid(idx_min);
    d_min_burn = dist_grid(idx_min);
end
end

function d = pair_distance(tle_prev, tle_next, t_query)
rp = propagate_tle_icrf_pos(tle_prev, t_query);
rn = propagate_tle_icrf_pos(tle_next, t_query);
d  = norm(rp - rn);
end

function r_icrf = propagate_tle_icrf_pos(tle_struct, times_utc)
times_prop = times_utc(:);
times_prop.TimeZone = 'UTC';
if isempty(tle_struct.Epoch.TimeZone)
    times_prop.TimeZone = '';
end
[r_icrf, ~] = propagateOrbit(times_prop, tle_struct, ...
    'OutputCoordinateFrame', 'inertial');
r_icrf = reshape(r_icrf, 3, []);
end

function val = ifelse_empty(user_val, default_val)
    if isempty(user_val)
        val = default_val;
    else
        val = user_val;
    end
end