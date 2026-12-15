function episodes = cluster_maneuver_episodes(cdm_arr, tle_tbl, t_start, t_end, opts)
% CLUSTER_MANEUVER_EPISODES  Stage 2 helper that collapses multi-day smeared
% Space-Track CDM triggers into distinct physical maneuver episodes BEFORE
% analysis-window clipping, and computes 1-orbit periodic mean da_net_m.
%
% Inputs:
%   cdm_arr : Full, unclipped obs.s_tgt.cdm or obs.s_chs.cdm struct array
%   tle_tbl : Deduplicated obs.tgt_tle_tbl or obs.chs_tle_tbl
%   t_start : Analysis window start (UTC datetime; [] to skip clipping)
%   t_end   : Analysis window end   (UTC datetime; [] to skip clipping)
%   opts    : Optional struct with fields:
%               .regime             ("GEO"|"MEO"|"LEO", inferred if omitted)
%               .a_med_m            (median semi-major axis in m)
%               .cluster_gap_hr     (max quiet gap to merge; GEO 18, MEO 6, LEO 2.5)
%               .settle_buffer_tles (post-burn OD settle steps, default 0; guarded)
%               .pre_buffer_tles    (optional pre-burn steps, default 0; guarded)
%               .n_stencil          (half-open 1-orbit stencil points 32..48, default 36)
%               .tgt_min_da_m       (|da_net_m| threshold for is_significant_tgt_ep)

    if nargin < 3, t_start = []; end
    if nargin < 4, t_end   = []; end
    if nargin < 5 || isempty(opts), opts = struct(); end

    episodes = struct([]);
    if isempty(cdm_arr) || isempty(tle_tbl)
        return;
    end

    det_idx = find([cdm_arr.maneuver_detected]);
    if isempty(det_idx)
        return;
    end

    mu = 3.986004418e14;

    % Resolve regime defaults from shared Stage 2 table
    reg_def            = resolve_cluster_defaults(tle_tbl, opts, mu);
    cluster_gap_hr     = get_opt(opts, 'cluster_gap_hr',     reg_def.cluster_gap_hr);
    settle_buffer_tles = max(0, round(get_opt(opts, 'settle_buffer_tles', 0)));
    pre_buffer_tles    = max(0, round(get_opt(opts, 'pre_buffer_tles',    0)));
    n_stencil          = max(32, min(48, round(get_opt(opts, 'n_stencil', 36))));
    tgt_min_da_m       = get_opt(opts, 'tgt_min_da_m',       reg_def.tgt_min_da_m);

    % Sort flagged intervals chronologically by (t1, t2)
    t1_det = [cdm_arr(det_idx).t1];
    t2_det = [cdm_arr(det_idx).t2];
    [~, ord] = sortrows([posixtime(t1_det(:)), posixtime(t2_det(:))]);
    det_idx  = det_idx(ord);
    n_det    = numel(det_idx);

    % Map each flagged interval to its bounding indices in tle_tbl
    tle_epochs = tle_tbl.EPOCH_DT;
    idx_t1 = zeros(n_det, 1);
    idx_t2 = zeros(n_det, 1);
    for i = 1:n_det
        c = cdm_arr(det_idx(i));
        idx_t1(i) = match_tle_idx(tle_epochs, c.t1);
        idx_t2(i) = match_tle_idx(tle_epochs, c.t2);
    end

    % Tight merge rule on the FULL cdm array (prevents single-linkage chaining)
    clusters = {};
    curr_members = 1;
    curr_max_t2  = cdm_arr(det_idx(1)).t2;
    for i = 2:n_det
        c = cdm_arr(det_idx(i));
        is_contiguous = (c.t1 <= curr_max_t2);
        gap_hr        = hours(c.t1 - curr_max_t2);
        if is_contiguous || (gap_hr <= cluster_gap_hr)
            curr_members(end+1) = i; %#ok<AGROW>
            if c.t2 > curr_max_t2
                curr_max_t2 = c.t2;
            end
        else
            clusters{end+1} = curr_members; %#ok<AGROW>
            curr_members = i;
            curr_max_t2  = c.t2;
        end
    end
    clusters{end+1} = curr_members;
    n_clust = numel(clusters);

    % Build episode structs with clean boundaries and non-overlapping guarded buffers
    n_tle             = height(tle_tbl);
    prev_post_tle_idx = 0;

    for m = 1:n_clust
        mem     = clusters{m};
        raw_ids = det_idx(mem);
        ep_cdm  = cdm_arr(raw_ids);

        idx_pre  = min(idx_t1(mem));
        idx_post = max(idx_t2(mem));

        % Guarded optional post-burn settle buffer (causal Space-Track OD tail)
        if settle_buffer_tles > 0
            if m < n_clust
                next_flag_idx_t1 = min(idx_t1(clusters{m+1}));
            else
                next_flag_idx_t1 = inf;
            end
            for s = 1:settle_buffer_tles
                cand = idx_post + 1;
                if cand <= n_tle && cand < next_flag_idx_t1
                    idx_post = cand;
                else
                    break;
                end
            end
        end

        % Separate optional pre-burn buffer (guarded against prior buffered idx_post)
        if pre_buffer_tles > 0
            for s = 1:pre_buffer_tles
                cand = idx_pre - 1;
                if cand >= 1 && cand > prev_post_tle_idx
                    idx_pre = cand;
                else
                    break;
                end
            end
        end

        % Update tracker BEFORE window-clipping continue so clipped episodes
        % still enforce the no-cross boundary on the first retained episode
        prev_post_tle_idx = idx_post;

        t_pre_clean  = tle_epochs(idx_pre);
        t_post_clean = tle_epochs(idx_post);

        % Episode start, end, and delta_v-weighted representative epoch
        n_m = numel(ep_cdm);
        tb_vec = repmat(t_pre_clean, 1, n_m);
        any_tburn_missing = false;
        for j = 1:n_m
            [tb_j, is_missing] = get_interval_burn_time(ep_cdm(j));
            tb_vec(j) = tb_j;
            any_tburn_missing = any_tburn_missing || is_missing;
        end
        t_ep_start = min(tb_vec);
        t_ep_end   = max(tb_vec);

        dv_vec = [ep_cdm.delta_v];
        w_dv   = dv_vec;
        w_dv(~isfinite(w_dv) | w_dv < 0) = 0;

        if any_tburn_missing || sum(w_dv) <= 0
            t_ep_rep = t_pre_clean + (t_post_clean - t_pre_clean) / 2;
        else
            dt_s     = seconds(tb_vec - t_ep_start);
            t_ep_rep = t_ep_start + seconds(sum(w_dv(:) .* dt_s(:)) / sum(w_dv));
        end

        % Clip AFTER clustering: retain episodes overlapping [t_start, t_end]
        if ~isempty(t_start) && ~isempty(t_end)
            overlaps = (t_ep_end >= t_start) && (t_ep_start <= t_end);
            if ~overlaps
                continue;
            end
        end

        % 1-orbit half-open periodic stencil mean semi-major axis (da_net_m)
        row_pre  = tle_tbl(idx_pre,  :);
        row_post = tle_tbl(idx_post, :);
        [a_pre_m, a_post_m, T_orb_sec] = periodic_mean_sma(row_pre, row_post, t_ep_rep, n_stencil, mu);
        da_net_m = a_post_m - a_pre_m;

        if any(isfinite(dv_vec))
            dv_peak_ms = max(dv_vec, [], 'omitnan');
            dv_sum_ms  = sum(dv_vec, 'omitnan');
        else
            dv_peak_ms = NaN;
            dv_sum_ms  = 0;
        end

        ep = struct();
        ep.t_pre_clean           = t_pre_clean;
        ep.t_post_clean          = t_post_clean;
        ep.idx_pre_tle           = idx_pre;
        ep.idx_post_tle          = idx_post;
        ep.t_ep_start            = t_ep_start;
        ep.t_ep_end              = t_ep_end;
        ep.t_ep_rep              = t_ep_rep;
        ep.a_pre_m               = a_pre_m;
        ep.a_post_m              = a_post_m;
        ep.da_net_m              = da_net_m;
        ep.T_orb_sec             = T_orb_sec;
        ep.n_raw_intervals       = n_m;
        ep.dv_peak_ms            = dv_peak_ms;
        ep.dv_sum_ms             = dv_sum_ms;
        ep.any_non_intersecting  = any(~[ep_cdm.orbits_intersect]);
        ep.is_significant_tgt_ep = isfinite(da_net_m) && (abs(da_net_m) >= tgt_min_da_m);
        ep.raw_cdm_indices       = raw_ids;

        if isempty(episodes)
            episodes = ep;
        else
            episodes(end+1) = ep; %#ok<AGROW>
        end
    end
end

%% ================= LOCAL HELPERS =================
function reg_def = resolve_cluster_defaults(tle_tbl, opts, mu)
    regime_ov = "";
    if isfield(opts, 'regime') && ~isempty(opts.regime)
        regime_ov = string(opts.regime);
    end
    a_med = [];
    if isfield(opts, 'a_med_m') && ~isempty(opts.a_med_m) && isfinite(opts.a_med_m)
        a_med = opts.a_med_m;
    elseif strlength(regime_ov) == 0
        [r0, v0] = propagate_tle_teme(tle_tbl(1, :), tle_tbl.EPOCH_DT(1));
        a_med    = 1 / (2 / norm(r0) - dot(v0, v0) / mu);
    end
    reg_def = get_regime_defaults(a_med, regime_ov);
end

function idx = match_tle_idx(tle_epochs, target_dt)
    [~, idx] = min(abs(seconds(tle_epochs - target_dt)));
end

function [tb, is_missing] = get_interval_burn_time(c)
    if isfield(c, 't_burn') && ~isempty(c.t_burn) && ~isnat(c.t_burn)
        tb         = c.t_burn;
        is_missing = false;
    else
        tb         = c.t1 + (c.t2 - c.t1) / 2;
        is_missing = true;
    end
end

function [a_pre_m, a_post_m, T_orb_sec] = periodic_mean_sma(row_pre, row_post, t_center, N_st, mu)
    [r_p0, v_p0] = propagate_tle_teme(row_pre,  t_center);
    [r_q0, v_q0] = propagate_tle_teme(row_post, t_center);
    a_p0 = 1 / (2 / norm(r_p0) - dot(v_p0, v_p0) / mu);
    a_q0 = 1 / (2 / norm(r_q0) - dot(v_q0, v_q0) / mu);
    a_0  = 0.5 * (a_p0 + a_q0);
    T_orb_sec = 2 * pi * sqrt((a_0^3) / mu);

    % Half-open periodic stencil: [-0.5, 0.5 - 1/N] * T_orb
    frac      = -0.5 + (0:(N_st - 1)) / N_st;
    t_stencil = t_center + seconds(frac * T_orb_sec);

    [r_pre,  v_pre]  = propagate_tle_teme(row_pre,  t_stencil);
    [r_post, v_post] = propagate_tle_teme(row_post, t_stencil);

    a_pre_vec  = 1 ./ (2 ./ vecnorm(r_pre,  2, 1) - sum(v_pre.^2,  1) ./ mu);
    a_post_vec = 1 ./ (2 ./ vecnorm(r_post, 2, 1) - sum(v_post.^2, 1) ./ mu);
    a_pre_vec(a_pre_vec <= 0)   = NaN;
    a_post_vec(a_post_vec <= 0) = NaN;

    a_pre_m  = mean(a_pre_vec,  'omitnan');
    a_post_m = mean(a_post_vec, 'omitnan');
end

function v = get_opt(s, f, d)
    if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end