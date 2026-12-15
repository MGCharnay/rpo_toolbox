function rel = teme_to_ric(varargin)
% TEME_TO_RIC Convert Target and Chaser inertial states into Target-centered RIC (Hill/RSW).
%
%   rel = teme_to_ric(s_target, s_chaser)
%   rel = teme_to_ric(s_target, s_chaser, 'IncludeJ2', true/false)
%   rel = teme_to_ric(r_target, v_target, r_chaser, v_chaser)
%   rel = teme_to_ric(r_target, v_target, r_chaser, v_chaser, 'IncludeJ2', true/false)
%
%   Accepts synchronized ICRF/GCRF/J2000/TEME states (matching frames required).
%   Defaults IncludeJ2 = true for struct inputs (SGP4/SDP4 pipelines) and
%   IncludeJ2 = false for raw 4-array inputs (pure two-body unit tests).

    P_t     = [];
    P_c     = [];
    unobs_t = [];
    unobs_c = [];
    post_t  = [];
    post_c  = [];

    % 1. Parse & Validate Inputs
    if nargin >= 2 && isstruct(varargin{1}) && isstruct(varargin{2})
        [r_t, v_t, r_c, v_c, epoch_utc, P_t, P_c, unobs_t, unobs_c, post_t, post_c] = ...
            parse_struct_inputs(varargin{1}, varargin{2});
        ric_opts = parse_ric_opts(varargin(3:end), true);
    elseif nargin >= 4 && isnumeric(varargin{1}) && isnumeric(varargin{2}) && ...
            isnumeric(varargin{3}) && isnumeric(varargin{4})
        r_t = ensure_3xN(varargin{1}, 'r_target');
        v_t = ensure_3xN(varargin{2}, 'v_target');
        r_c = ensure_3xN(varargin{3}, 'r_chaser');
        v_c = ensure_3xN(varargin{4}, 'v_chaser');
        n = size(r_t, 2);
        assert(size(v_t, 2) == n && size(r_c, 2) == n && size(v_c, 2) == n, ...
            'All four Cartesian arrays must have the same number of columns N.');
        epoch_utc = NaT(1, 0, 'TimeZone', 'UTC');
        ric_opts  = parse_ric_opts(varargin(5:end), false);
    else
        error('teme_to_ric:InvalidNumInputs', ...
            'Expected (s_target, s_chaser, ...) or (r_target, v_target, r_chaser, v_chaser, ...).');
    end

    assert(all(isfinite([r_t(:); v_t(:); r_c(:); v_c(:)])), ...
        'Input inertial position and velocity vectors must be finite.');

    n = size(r_t, 2);
    has_cov = ~isempty(P_t) && ~isempty(P_c);

    mu = 3.986004418e14;
    Re = 6378137.0;
    J2 = 1.08262668e-3;

    % 2. Preallocate Outputs
    r_ric              = zeros(3, n);
    v_ric              = zeros(3, n);
    r_curv             = zeros(3, n);
    v_curv             = zeros(3, n);
    range_m            = zeros(1, n);
    range_rate         = zeros(1, n);
    rel_speed_ric      = zeros(1, n);
    rel_speed_inertial = zeros(1, n);
    d_theta_deg        = zeros(1, n);
    d_phi_deg          = zeros(1, n);
    omega_ric          = zeros(1, n);
    omega_vec_ric      = zeros(3, n);
    Q_teme2ric         = zeros(3, 3, n);

    if has_cov
        P_rel_ric       = zeros(3, 3, n);
        sigma_ric       = zeros(3, n);
        sigma_range_lin = nan(1, n);
    else
        P_rel_ric       = [];
        sigma_ric       = [];
        sigma_range_lin = [];
    end

    % 3. Compute Rectilinear (Hill/CW) and Curvilinear RIC States
    for k = 1:n
        rt = r_t(:, k);
        vt = v_t(:, k);
        rc = r_c(:, k);
        vc = v_c(:, k);

        rt_mag = norm(rt);
        rc_mag = norm(rc);
        assert(rt_mag > 0 && rc_mag > 0, ...
            'Position vectors must be non-zero (index %d).', k);

        h_t   = cross(rt, vt);
        h_mag = norm(h_t);
        assert(h_mag > 1e-6, ...
            'Target state is degenerate (r_target and v_target are collinear at index %d).', k);

        R_hat = rt / rt_mag;
        C_hat = h_t / h_mag;
        I_hat = cross(C_hat, R_hat);
        Q     = [R_hat.'; I_hat.'; C_hat.']; % Inertial -> RIC

        Q_teme2ric(:, :, k) = Q;

        % Instantaneous angular velocity of Target RIC frame (optional J2 nodal rate omega_R)
        omega_C   = h_mag / (rt_mag^2);
        omega_R   = 0;
        omega_vec = h_t / (rt_mag^2);
        if ric_opts.include_j2
            z_r  = rt(3) / rt_mag;
            fac  = -1.5 * J2 * mu * (Re^2) / (rt_mag^5);
            a_j2 = fac * [rt(1) * (1 - 5 * z_r^2); ...
                          rt(2) * (1 - 5 * z_r^2); ...
                          rt(3) * (3 - 5 * z_r^2)];
            omega_R   = (rt_mag / h_mag) * dot(a_j2, C_hat);
            omega_vec = omega_vec + omega_R * R_hat;
        end

        omega_ric(k)        = omega_C;
        omega_vec_ric(:, k) = [omega_R; 0; omega_C];

        dr = rc - rt;
        dv = vc - vt;

        rho     = Q * dr;
        rho_dot = Q * (dv - cross(omega_vec, dr));

        r_ric(:, k) = rho;
        v_ric(:, k) = rho_dot;

        d = norm(dr);
        range_m(k)            = d;
        rel_speed_ric(k)      = norm(rho_dot);
        rel_speed_inertial(k) = norm(dv);
        if d > 1e-12
            range_rate(k) = dot(dr, dv) / d;
        else
            range_rate(k) = 0;
        end

        % Propagated relative uncertainty (if covariances provided)
        if has_cov
            P_rel_in = P_t(:, :, k) + P_c(:, :, k);
            P_k      = Q * P_rel_in * Q.';
            P_k      = 0.5 * (P_k + P_k.');
            P_rel_ric(:, :, k) = P_k;
            sigma_ric(:, k)    = sqrt(max(0, diag(P_k)));
            if d > 1e-12
                u_hat = dr / d;
                sigma_range_lin(k) = sqrt(max(0, u_hat.' * P_rel_in * u_hat));
            end
        end

        % Curvilinear RIC position & exact kinematic time derivative
        rc_ric    = Q * rc;
        vc_in_ric = Q * (vc - cross(omega_vec, rc));

        x  = rc_ric(1);    y  = rc_ric(2);    z  = rc_ric(3);
        vx = vc_in_ric(1); vy = vc_in_ric(2); vz = vc_in_ric(3);
        xy2 = x^2 + y^2;
        xy  = sqrt(xy2);

        dtheta = atan2(y, x);
        dphi   = asin(max(-1, min(1, z / rc_mag)));

        rc_dot = dot(rc_ric, vc_in_ric) / rc_mag;
        rt_dot = dot(rt, vt) / rt_mag;

        if xy2 > 1e-12
            dtheta_dot = (x * vy - y * vx) / xy2;
            dphi_dot   = (vz * rc_mag - z * rc_dot) / (rc_mag * xy);
        else
            dtheta_dot = 0;
            dphi_dot   = 0;
        end

        r_curv(:, k) = [rc_mag - rt_mag; rt_mag * dtheta; rt_mag * dphi];
        v_curv(:, k) = [ ...
            rc_dot - rt_dot; ...
            rt_dot * dtheta + rt_mag * dtheta_dot; ...
            rt_dot * dphi   + rt_mag * dphi_dot];

        d_theta_deg(k) = rad2deg(dtheta);
        d_phi_deg(k)   = rad2deg(dphi);
    end

    % Continuous unwrapped phase & along-track arc (avoids +/-180 deg branch jump)
    if n > 1
        dtheta_rad_u = unwrap(deg2rad(d_theta_deg));
    else
        dtheta_rad_u = deg2rad(d_theta_deg);
    end
    d_theta_unwrapped_deg = rad2deg(dtheta_rad_u);
    r_curv_unwrapped      = [r_curv(1, :); vecnorm(r_t, 2, 1) .* dtheta_rad_u; r_curv(3, :)];

    if ~isempty(unobs_t) && ~isempty(unobs_c)
        unobserved_transfer = unobs_t | unobs_c;
    else
        unobserved_transfer = false(1, n);
    end

    if ~isempty(post_t) && ~isempty(post_c)
        post_maneuver_flag = post_t | post_c;
    else
        post_maneuver_flag = false(1, n);
    end

    % 4. Package Output Struct
    rel = struct( ...
        'frame',                 "RIC", ...
        'epoch_utc',             epoch_utc, ...
        'include_j2',            ric_opts.include_j2, ...
        'r_ric',                 r_ric, ...
        'v_ric',                 v_ric, ...
        'r_curv',                r_curv, ...
        'v_curv',                v_curv, ...
        'r_curv_unwrapped',      r_curv_unwrapped, ...
        'range',                 range_m, ...
        'range_rate',            range_rate, ...
        'rel_speed_ric',         rel_speed_ric, ...
        'rel_speed_inertial',    rel_speed_inertial, ...
        'd_theta_deg',           d_theta_deg, ...
        'd_theta_unwrapped_deg', d_theta_unwrapped_deg, ...
        'd_phi_deg',             d_phi_deg, ...
        'omega_ric',             omega_ric, ...
        'omega_vec_ric',         omega_vec_ric, ...
        'Q_teme2ric',            Q_teme2ric, ...
        'P_rel_ric',             P_rel_ric, ...
        'sigma_ric',             sigma_ric, ...
        'sigma_range_lin',       sigma_range_lin, ...
        'unobserved_transfer',   unobserved_transfer, ...
        'post_maneuver_flag',    post_maneuver_flag);
end

%% --- Local Helpers ---

function [r_t, v_t, r_c, v_c, epoch_utc, P_t, P_c, unobs_t, unobs_c, post_t, post_c] = ...
        parse_struct_inputs(s_t, s_c)
    assert(isstruct(s_t) && isstruct(s_c), ...
        'Struct syntax expects two structs from get_expected_orbital_state.');
    assert(~isempty(s_t) && ~isempty(s_c), ...
        'Target and Chaser state structs must be non-empty.');

    valid_frames = ["ICRF", "GCRF", "J2000", "TEME"];
    has_frame = isfield(s_t, 'frame') && isfield(s_c, 'frame');
    has_epoch = isfield(s_t, 'epoch_utc') && isfield(s_c, 'epoch_utc');
    has_icrf  = all(isfield(s_t, {'r_icrf', 'v_icrf'})) && all(isfield(s_c, {'r_icrf', 'v_icrf'}));
    has_teme  = all(isfield(s_t, {'r_teme', 'v_teme'})) && all(isfield(s_c, {'r_teme', 'v_teme'}));
    assert(has_icrf || has_teme, ...
        'Input structs must contain ("r_icrf","v_icrf") or ("r_teme","v_teme") fields.');

    if has_icrf
        r_fld = 'r_icrf'; v_fld = 'v_icrf';
    else
        r_fld = 'r_teme'; v_fld = 'v_teme';
    end

    has_cov   = isfield(s_t, 'P_r_icrf') && isfield(s_c, 'P_r_icrf');
    has_unobs = isfield(s_t, 'unobserved_transfer') && isfield(s_c, 'unobserved_transfer');
    has_post  = isfield(s_t, 'post_maneuver_flag') && isfield(s_c, 'post_maneuver_flag');

    P_t = []; P_c = [];
    unobs_t = []; unobs_c = [];
    post_t  = []; post_c  = [];

    % Case A: Scalar Structure-of-Arrays (SoA) structs
    if isscalar(s_t) && isscalar(s_c)
        if has_frame
            ft = upper(strtrim(string(s_t.frame)));
            fc = upper(strtrim(string(s_c.frame)));
            assert(ft == fc && ismember(ft, valid_frames), ...
                'Target ("%s") and Chaser ("%s") must share a valid inertial frame.', ft, fc);
        end
        r_t = ensure_3xN(s_t.(r_fld), ['s_target.' r_fld]);
        v_t = ensure_3xN(s_t.(v_fld), ['s_target.' v_fld]);
        r_c = ensure_3xN(s_c.(r_fld), ['s_chaser.' r_fld]);
        v_c = ensure_3xN(s_c.(v_fld), ['s_chaser.' v_fld]);
        n = size(r_t, 2);
        assert(size(v_t, 2) == n && size(r_c, 2) == n && size(v_c, 2) == n, ...
            'Target and Chaser state arrays must have the same number of columns N.');

        if has_cov && ~isempty(s_t.P_r_icrf) && ~isempty(s_c.P_r_icrf)
            assert(size(s_t.P_r_icrf, 1) == 3 && size(s_t.P_r_icrf, 2) == 3 && size(s_t.P_r_icrf, 3) == n && ...
                   size(s_c.P_r_icrf, 1) == 3 && size(s_c.P_r_icrf, 2) == 3 && size(s_c.P_r_icrf, 3) == n, ...
                'P_r_icrf must be 3x3xN matching state column count N.');
            P_t = double(s_t.P_r_icrf);
            P_c = double(s_c.P_r_icrf);
        end

        if has_epoch && ~isempty(s_t.epoch_utc) && ~isempty(s_c.epoch_utc)
            t_t = s_t.epoch_utc(:).'; t_t.TimeZone = 'UTC';
            t_c = s_c.epoch_utc(:).'; t_c.TimeZone = 'UTC';
            assert(numel(t_t) == n && numel(t_c) == n, ...
                'epoch_utc length must match number of state columns N.');
            max_dt = max(abs(seconds(t_c - t_t)));
            assert(max_dt <= 1e-3, ...
                'Target and Chaser epochs differ by up to %.3f s (tolerance 1 ms).', max_dt);
            epoch_utc = t_t;
        else
            epoch_utc = NaT(1, 0, 'TimeZone', 'UTC');
        end

        if has_unobs && numel(s_t.unobserved_transfer) == n && numel(s_c.unobserved_transfer) == n
            unobs_t = logical(s_t.unobserved_transfer(:).');
            unobs_c = logical(s_c.unobserved_transfer(:).');
        end
        if has_post && numel(s_t.post_maneuver_flag) == n && numel(s_c.post_maneuver_flag) == n
            post_t = logical(s_t.post_maneuver_flag(:).');
            post_c = logical(s_c.post_maneuver_flag(:).');
        end
        return;
    end

    % Case B: Legacy 1xN / Nx1 Array-of-Structs (AoS)
    assert(numel(s_t) == numel(s_c), ...
        'Target and Chaser struct arrays must have the same length.');

    n   = numel(s_t);
    r_t = zeros(3, n);
    v_t = zeros(3, n);
    r_c = zeros(3, n);
    v_c = zeros(3, n);

    if has_cov && ~isempty(s_t(1).P_r_icrf) && ~isempty(s_c(1).P_r_icrf)
        P_t = zeros(3, 3, n);
        P_c = zeros(3, 3, n);
    end
    if has_epoch
        epoch_utc = NaT(1, n, 'TimeZone', 'UTC');
    else
        epoch_utc = NaT(1, 0, 'TimeZone', 'UTC');
    end
    if has_unobs
        unobs_t = false(1, n);
        unobs_c = false(1, n);
    end
    if has_post
        post_t = false(1, n);
        post_c = false(1, n);
    end

    for k = 1:n
        if has_frame
            ft = upper(strtrim(string(s_t(k).frame)));
            fc = upper(strtrim(string(s_c(k).frame)));
            assert(ft == fc && ismember(ft, valid_frames), ...
                'Target ("%s") and Chaser ("%s") must share a valid inertial frame (index %d).', ...
                ft, fc, k);
        end
        if has_epoch
            t_t = s_t(k).epoch_utc; t_t.TimeZone = 'UTC';
            t_c = s_c(k).epoch_utc; t_c.TimeZone = 'UTC';
            assert(abs(seconds(t_c - t_t)) <= 1e-3, ...
                'Target (%s) and Chaser (%s) epochs do not match at index %d.', ...
                char(t_t), char(t_c), k);
            epoch_utc(k) = t_t;
        end
        r_t(:, k) = s_t(k).(r_fld)(:);
        v_t(:, k) = s_t(k).(v_fld)(:);
        r_c(:, k) = s_c(k).(r_fld)(:);
        v_c(:, k) = s_c(k).(v_fld)(:);
        if ~isempty(P_t)
            P_t(:, :, k) = double(s_t(k).P_r_icrf);
            P_c(:, :, k) = double(s_c(k).P_r_icrf);
        end
        if has_unobs
            unobs_t(k) = logical(s_t(k).unobserved_transfer);
            unobs_c(k) = logical(s_c(k).unobserved_transfer);
        end
        if has_post
            post_t(k) = logical(s_t(k).post_maneuver_flag);
            post_c(k) = logical(s_c(k).post_maneuver_flag);
        end
    end
end

function ric_opts = parse_ric_opts(args, default_j2)
ric_opts = struct('include_j2', logical(default_j2));
if isempty(args)
    return;
end
if numel(args) == 1 && isstruct(args{1})
    s = args{1};
    if isfield(s, 'include_j2') && ~isempty(s.include_j2)
        ric_opts.include_j2 = logical(s.include_j2);
    end
    return;
end
assert(mod(numel(args), 2) == 0, ...
    'Optional arguments must be a single opts struct or Name-Value pairs.');
for k = 1:2:numel(args)
    name = lower(strtrim(string(args{k})));
    val  = args{k + 1};
    switch name
        case {"includej2", "include_j2"}
            ric_opts.include_j2 = logical(val);
        otherwise
            error('teme_to_ric:UnknownOption', 'Unknown option "%s".', name);
    end
end
end

function M = ensure_3xN(arr, name)
    assert(isnumeric(arr) && ndims(arr) == 2 && ~isempty(arr), ...
        'Input "%s" must be a non-empty 2D numeric array (3xN).', name);
    if size(arr, 1) == 3
        M = double(arr);
    elseif isvector(arr) && numel(arr) == 3
        M = double(arr(:));
    else
        error('teme_to_ric:InvalidDimensions', ...
            'Input "%s" must be 3xN (got %dx%d).', name, size(arr, 1), size(arr, 2));
    end
end