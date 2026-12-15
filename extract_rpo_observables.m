function obs = extract_rpo_observables(target_csv, chaser_csv, t_start, t_end, dt, opts)
% EXTRACT_RPO_OBSERVABLES  Stage 1 (Pure Data Generation — No Analysis).
% Computes synchronized Target/Chaser ICRF states, Target-centered RIC
% relative coordinates, propagated uncertainties, and detected maneuver records
% over [t_start, t_end] in a single pass per satellite.

if nargin < 6 || isempty(opts), opts = struct(); end
t_start = ensure_utc(t_start);
t_end   = ensure_utc(t_end);
t_wall  = tic;

toolbox_opts = get_opt(opts, 'toolbox_opts', struct('warn_on_maneuver', false));
include_j2   = get_opt(opts, 'include_j2', true);
verbose      = get_opt(opts, 'verbose', true);

%% 1. Build Time Grid
t_grid = t_start : dt : t_end;
if t_grid(end) < t_end
    t_grid(end + 1) = t_end;
end

if verbose
    fprintf('=== Stage 1: Generating RIC Dataset (%.1f days, %d epochs) ===\n', ...
        days(t_end - t_start), numel(t_grid));
end

%% 2. Propagate Target & Chaser States (Single Pass + Live Progress Bar)
s_tgt = eval_state_single_pass(target_csv, t_grid, toolbox_opts, '1/2 Target', verbose);
s_chs = eval_state_single_pass(chaser_csv, t_grid, toolbox_opts, '2/2 Chaser', verbose);

%% 3. Transform to Target-Centered RIC Frame (with J2 & Propagated Uncertainty)
rel = teme_to_ric(s_tgt, s_chs, 'IncludeJ2', include_j2);

%% 4. Pack Raw Output (No Analytical Thresholds Applied)
obs.meta.target_csv = string(target_csv);
obs.meta.chaser_csv = string(chaser_csv);
obs.meta.t_start    = t_start;
obs.meta.t_end      = t_end;
obs.meta.dt         = dt;
obs.meta.frame      = s_tgt.frame;
obs.meta.include_j2 = include_j2;

obs.t_grid         = t_grid;
obs.s_tgt          = s_tgt;
obs.s_chs          = s_chs;
obs.rel            = rel;
obs.confirmed_mask = ~rel.unobserved_transfer;

% Reuse identically deduplicated TLE tables directly from get_expected_orbital_state
obs.tgt_tle_tbl = s_tgt.tle_tbl_dedup;
obs.chs_tle_tbl = s_chs.tle_tbl_dedup;

if verbose
    n_tgt_b = 0; if ~isempty(s_tgt.cdm), n_tgt_b = sum([s_tgt.cdm.maneuver_detected]); end
    n_chs_b = 0; if ~isempty(s_chs.cdm), n_chs_b = sum([s_chs.cdm.maneuver_detected]); end
    n_unobs = sum(~obs.confirmed_mask);

    if any(obs.confirmed_mask)
        min_r_km = min(rel.range(obs.confirmed_mask)) / 1e3;
    else
        min_r_km = NaN;
    end
    fprintf(['=== Done in %.1f s | Confirmed min range: %.2f km ' ...
        '| Burns: Tgt=%d, Chs=%d | Unobserved-transfer epochs: %d ===\n'], ...
        toc(t_wall), min_r_km, n_tgt_b, n_chs_b, n_unobs);
end
end

%% ================= LOCAL HELPERS =================
function t = ensure_utc(t)
    if ~isdatetime(t)
        t = datetime(t, 'TimeZone', 'UTC');
    else
        t.TimeZone = 'UTC';
    end
end

function val = get_opt(s, field, default_val)
    if isfield(s, field) && ~isempty(s.(field)), val = s.(field); else, val = default_val; end
end

function s_full = eval_state_single_pass(csv_path, t_grid, toolbox_opts, label, verbose)
t_loop   = tic;
prev_len = 0;

call_opts = toolbox_opts;
if verbose
    call_opts.progress_cb = @on_progress;
else
    call_opts.progress_cb = [];
end

s_full = get_expected_orbital_state(csv_path, t_grid, call_opts);

    function on_progress(k, n)
        prev_len = print_bar(label, k, n, t_loop, prev_len);
    end
end

function prev_len = print_bar(label, k, n, t_tic, prev_len)
    width = 24;
    frac  = min(1, max(0, k / max(1, n)));
    n_eq  = round(frac * width);
    bar_s = [repmat('#', 1, n_eq), repmat('-', 1, width - n_eq)];

    el  = toc(t_tic);
    eta = el * (n - k) / max(1, k);
    msg = sprintf('[%-12s] [%s] %5.1f%% (%d/%d) | %.1fs | ETA %.1fs', ...
        label, bar_s, 100*frac, k, n, el, eta);

    if prev_len > 0
        fprintf(repmat('\b', 1, prev_len));
    end
    fprintf('%s', msg);

    if k >= n
        fprintf('\n');
        prev_len = 0;
    else
        prev_len = numel(msg);
    end
end