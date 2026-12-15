function mc = generate_rpo_mc_ensemble(obs, opts)
% GENERATE_RPO_MC_ENSEMBLE Build correlated Monte Carlo RPO trajectories ONCE.
%
%   mc = generate_rpo_mc_ensemble(obs)
%   mc = generate_rpo_mc_ensemble(obs, opts)
%
%   Outputs a struct `mc` whose trajectory fields are (n_mc x N) matrices,
%   plus `mc.nom` with identical field names in (1 x N) deterministic form.
%   Any vectorized 1-line metric `fn(s)` works identically on `mc.nom` and `mc`.
%
%   Optional fields in opts:
%     .n_mc               (default: 1000) Number of Monte Carlo realizations
%     .seed               (default: 42)   RNG seed for reproducibility
%     .exclude_unobserved (default: true) Set valid_mask to exclude unobserved_transfer
%     .oscillate_rc       (default: true) 1/rev radial & cross-track orbital modulation
%     .store_ric          (default: true) Also store component matrices mc.R, mc.I, mc.C

    if nargin < 2 || isempty(opts), opts = struct(); end
    n_mc               = get_opt_local(opts, 'n_mc', 1000);
    seed               = get_opt_local(opts, 'seed', 42);
    exclude_unobserved = logical(get_opt_local(opts, 'exclude_unobserved', true));
    oscillate_rc       = logical(get_opt_local(opts, 'oscillate_rc', true));
    store_ric          = logical(get_opt_local(opts, 'store_ric', true));

    rel   = obs.rel;
    s_tgt = obs.s_tgt;
    s_chs = obs.s_chs;

    assert(isfield(s_tgt, 'P_r_icrf') && ~isempty(s_tgt.P_r_icrf) && ...
           isfield(s_chs, 'P_r_icrf') && ~isempty(s_chs.P_r_icrf), ...
        'obs must contain s_tgt.P_r_icrf and s_chs.P_r_icrf from updated Stage 1.');

    if isfield(s_tgt, 'r_icrf')
        r_t = s_tgt.r_icrf; v_t = s_tgt.v_icrf;
        r_c = s_chs.r_icrf; v_c = s_chs.v_icrf;
    else
        r_t = s_tgt.r_teme; v_t = s_tgt.v_teme;
        r_c = s_chs.r_teme; v_c = s_chs.v_teme;
    end

    n = size(r_t, 2);
    t_grid = obs.t_grid(:).';
    t_grid.TimeZone = 'UTC';
    t_sec = seconds(t_grid - t_grid(1));

    if n > 1
        dt_sec = [0.5 * (t_sec(2) - t_sec(1)), ...
                  0.5 * (t_sec(3:end) - t_sec(1:end-2)), ...
                  0.5 * (t_sec(end) - t_sec(end - 1))];
    else
        dt_sec = 0;
    end
    dt_hr = dt_sec / 3600;

    if isfield(obs, 'confirmed_mask') && numel(obs.confirmed_mask) == n
        confirmed_mask = logical(obs.confirmed_mask(:).');
    else
        confirmed_mask = ~rel.unobserved_transfer;
    end

    if exclude_unobserved
        valid_mask = confirmed_mask;
    else
        valid_mask = true(1, n);
    end

    if isfield(rel, 'omega_vec_ric') && ~isempty(rel.omega_vec_ric)
        omega_t_ric_all = rel.omega_vec_ric;
    else
        omega_t_ric_all = [zeros(1, n); zeros(1, n); rel.omega_ric];
    end

    % 1. Per-satellite RIC bases, Cholesky factors, and instantaneous angular rates
    [Qt_all, Lt_all, wt_orb] = build_sat_ric_info(r_t, v_t, s_tgt.P_r_icrf);
    [Qc_all, Lc_all, wc_orb] = build_sat_ric_info(r_c, v_c, s_chs.P_r_icrf);

    % 2. Independent per-satellite TLE-node weights (continuous at exact, split at t_burn)
    [nt_l, nt_r, wt_l, wt_r, n_nodes_t] = build_sat_node_weights(s_tgt, t_grid);
    [nc_l, nc_r, wc_l, wc_r, n_nodes_c] = build_sat_node_weights(s_chs, t_grid);

    % 3. Mean orbital phase angles for 1/rev radial & cross-track modulation
    mu = 3.986004418e14;
    a_t_med = median(s_tgt.a(isfinite(s_tgt.a) & s_tgt.a > 0));
    a_c_med = median(s_chs.a(isfinite(s_chs.a) & s_chs.a > 0));
    theta_t = sqrt(mu / a_t_med^3) * t_sec;
    theta_c = sqrt(mu / a_c_med^3) * t_sec;

    % 4. Draw independent standard-normal TLE node perturbations
    rng_state   = rng;
    cleanup_rng = onCleanup(@() rng(rng_state)); %#ok<NASGU>
    rng(seed, 'twister');

    if oscillate_rc
        n_dim = 5; % [zR1; zR2; zI; zC1; zC2]
    else
        n_dim = 3; % [zR; zI; zC]
    end
    Z_tgt = randn(n_dim, n_mc, n_nodes_t);
    Z_chs = randn(n_dim, n_mc, n_nodes_c);

    % 5. Preallocate (n_mc x N) observable matrices
    range_mc      = zeros(n_mc, n);
    rel_speed_mc  = zeros(n_mc, n);
    range_rate_mc = zeros(n_mc, n);
    if store_ric
        R_mc = zeros(n_mc, n);
        I_mc = zeros(n_mc, n);
        C_mc = zeros(n_mc, n);
    end

    for k = 1:n
        zt_raw = wt_l(k) * Z_tgt(:, :, nt_l(k)) + wt_r(k) * Z_tgt(:, :, nt_r(k));
        zc_raw = wc_l(k) * Z_chs(:, :, nc_l(k)) + wc_r(k) * Z_chs(:, :, nc_r(k));

        Lt = Lt_all(:, :, k);  Qt = Qt_all(:, :, k);  nt = wt_orb(k);
        Lc = Lc_all(:, :, k);  Qc = Qc_all(:, :, k);  nc = wc_orb(k);

        if oscillate_rc
            ct = cos(theta_t(k)); st = sin(theta_t(k));
            cc = cos(theta_c(k)); sc = sin(theta_c(k));

            zRt = ct * zt_raw(1, :) + st * zt_raw(2, :);
            zCt = ct * zt_raw(4, :) + st * zt_raw(5, :);
            zRc = cc * zc_raw(1, :) + sc * zc_raw(2, :);
            zCc = cc * zc_raw(4, :) + sc * zc_raw(5, :);

            dzRt = -st * zt_raw(1, :) + ct * zt_raw(2, :);
            dzCt = -st * zt_raw(4, :) + ct * zt_raw(5, :);
            dzRc = -sc * zc_raw(1, :) + cc * zc_raw(2, :);
            dzCc = -sc * zc_raw(4, :) + cc * zc_raw(5, :);

            dr_t_own = Lt * [zRt; zt_raw(3, :); zCt];
            dr_c_own = Lc * [zRc; zc_raw(3, :); zCc];

            % CW-consistent own-RIC velocity perturbations (spike-free at t_burn)
            dv_t_own = [nt * Lt(1,1) * dzRt; ...
                        -2 * nt * dr_t_own(1, :); ...
                        nt * (Lt(3,1) * dzRt + Lt(3,3) * dzCt)];
            dv_c_own = [nc * Lc(1,1) * dzRc; ...
                        -2 * nc * dr_c_own(1, :); ...
                        nc * (Lc(3,1) * dzRc + Lc(3,3) * dzCc)];
        else
            dr_t_own = Lt * zt_raw;
            dr_c_own = Lc * zc_raw;
            dv_t_own = [zeros(1, n_mc); -2 * nt * dr_t_own(1, :); zeros(1, n_mc)];
            dv_c_own = [zeros(1, n_mc); -2 * nc * dr_c_own(1, :); zeros(1, n_mc)];
        end

        % Map each satellite's own-RIC perturbation to ICRF via Transport Theorem
        dr_t_icrf = Qt.' * dr_t_own;
        dr_c_icrf = Qc.' * dr_c_own;
        dv_t_icrf = Qt.' * (dv_t_own + [-nt * dr_t_own(2, :); nt * dr_t_own(1, :); zeros(1, n_mc)]);
        dv_c_icrf = Qc.' * (dv_c_own + [-nc * dr_c_own(2, :); nc * dr_c_own(1, :); zeros(1, n_mc)]);

        % Project relative perturbation into Target's RIC frame
        Q_rel = rel.Q_teme2ric(:, :, k);
        om_R  = omega_t_ric_all(1, k);
        om_C  = omega_t_ric_all(3, k);

        dr_rel_ric = Q_rel * (dr_c_icrf - dr_t_icrf);
        om_x_dr    = [-om_C * dr_rel_ric(2, :); ...
                       om_C * dr_rel_ric(1, :) - om_R * dr_rel_ric(3, :); ...
                       om_R * dr_rel_ric(2, :)];
        dv_rel_ric = Q_rel * (dv_c_icrf - dv_t_icrf) - om_x_dr;

        R_k   = rel.r_ric(:, k) + dr_rel_ric;
        V_k   = rel.v_ric(:, k) + dv_rel_ric;
        rng_k = vecnorm(R_k, 2, 1);

        range_mc(:, k)      = rng_k.';
        rel_speed_mc(:, k)  = vecnorm(V_k, 2, 1).';
        range_rate_mc(:, k) = (dot(R_k, V_k, 1) ./ max(rng_k, 1e-12)).';

        if store_ric
            R_mc(:, k) = R_k(1, :).';
            I_mc(:, k) = R_k(2, :).';
            C_mc(:, k) = R_k(3, :).';
        end
    end

    % 6. Build matching deterministic sub-struct `nom` (same field names, 1 x N)
    nom = struct( ...
        't_grid',        t_grid, ...
        'dt_sec',        dt_sec, ...
        'dt_hr',         dt_hr, ...
        'valid_mask',    valid_mask, ...
        'range',         rel.range, ...
        'rel_speed_ric', rel.rel_speed_ric, ...
        'range_rate',    rel.range_rate);
    if store_ric
        nom.R = rel.r_ric(1, :);
        nom.I = rel.r_ric(2, :);
        nom.C = rel.r_ric(3, :);
    end

    mc = struct( ...
        'n_mc',               n_mc, ...
        'seed',               seed, ...
        'exclude_unobserved', exclude_unobserved, ...
        'oscillate_rc',       oscillate_rc, ...
        't_grid',             t_grid, ...
        'dt_sec',             dt_sec, ...
        'dt_hr',              dt_hr, ...
        'valid_mask',         valid_mask, ...
        'confirmed_mask',     confirmed_mask, ...
        'unobserved_hr',      sum(dt_hr(~confirmed_mask)), ...
        'post_maneuver_hr',   sum(dt_hr(rel.post_maneuver_flag)), ...
        'range',              range_mc, ...
        'rel_speed_ric',      rel_speed_mc, ...
        'range_rate',         range_rate_mc, ...
        'nom',                nom);
    if store_ric
        mc.R = R_mc;
        mc.I = I_mc;
        mc.C = C_mc;
    end
end

%% --- Local Helpers ---

function val = get_opt_local(s, field, default_val)
    if isfield(s, field) && ~isempty(s.(field)), val = s.(field); else, val = default_val; end
end

function [Q_all, L_all, w_orb] = build_sat_ric_info(r_icrf, v_icrf, P_icrf)
    n     = size(r_icrf, 2);
    Q_all = zeros(3, 3, n);
    L_all = zeros(3, 3, n);
    w_orb = zeros(1, n);

    for k = 1:n
        rk    = r_icrf(:, k);
        vk    = v_icrf(:, k);
        rm    = norm(rk);
        R_hat = rk / rm;
        h_vec = cross(rk, vk);
        hm    = norm(h_vec);
        C_hat = h_vec / hm;
        I_hat = cross(C_hat, R_hat);
        Q     = [R_hat.'; I_hat.'; C_hat.'];

        P_ric = Q * P_icrf(:, :, k) * Q.';
        P_ric = 0.5 * (P_ric + P_ric.');
        [L_ric, flag] = chol(P_ric, 'lower');
        if flag ~= 0
            [V, D] = eig(P_ric);
            L_ric  = V * diag(sqrt(max(diag(D), 0)));
        end

        Q_all(:, :, k) = Q;
        L_all(:, :, k) = L_ric;
        w_orb(k)       = hm / (rm^2);
    end
end

function [node_l, node_r, w_l, w_r, n_nodes] = build_sat_node_weights(s_sat, t_grid)
    epochs = s_sat.tle_tbl_dedup.EPOCH_DT(:);
    epochs.TimeZone = 'UTC';
    m_tle = numel(epochs);
    n     = numel(t_grid);

    node_l = ones(1, n);
    node_r = ones(1, n);
    w_l    = ones(1, n);
    w_r    = zeros(1, n);

    if m_tle == 1
        n_nodes = 1;
        return;
    end

    is_before = t_grid <= epochs(1);
    is_after  = t_grid >= epochs(end);
    node_l(is_after) = m_tle;
    node_r(is_after) = m_tle;

    bin   = discretize(t_grid, epochs);
    modes = s_sat.blending_mode;

    for k = 1:n
        if is_before(k) || is_after(k) || isnan(bin(k))
            continue;
        end
        i = bin(k);
        if t_grid(k) == epochs(i) || modes(k) == "maneuver_switch_prev"
            node_l(k) = i;     node_r(k) = i;
            w_l(k)    = 1;     w_r(k)    = 0;
        elseif modes(k) == "maneuver_switch_next"
            node_l(k) = i + 1; node_r(k) = i + 1;
            w_l(k)    = 1;     w_r(k)    = 0;
        else
            tau = seconds(t_grid(k) - epochs(i)) / seconds(epochs(i + 1) - epochs(i));
            wl  = 0.5 * (1 + cos(pi * tau));
            wr  = 1 - wl;
            nrm = sqrt(wl^2 + wr^2);
            node_l(k) = i;     node_r(k) = i + 1;
            w_l(k)    = wl / nrm;
            w_r(k)    = wr / nrm;
        end
    end

    [~, ~, ic] = unique([node_l, node_r]);
    node_l  = ic(1:n).';
    node_r  = ic(n + 1 : end).';
    n_nodes = max(ic);
end