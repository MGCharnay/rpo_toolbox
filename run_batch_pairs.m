% =========================================================================
% One-Click Batch Driver for RPO Pair Analysis (1 - 100+ Pairs)
% - Runs Stage 1 ONLY if cache_stage1/obs_<case_tag>.mat is missing
%   (or RUN_STAGE1 == true).
% - Runs Stage 2 via prototyping_loop.m in an isolated function workspace.
% - Fault-tolerant: logs failed pairs and continues the batch.
% - Exports paper-ready CSVs + full MAT archive in results/.
% =========================================================================
clear; clc;

%% 0. Batch Configuration
MANIFEST_FILE    = 'pairs_manifest.csv';
CSV_DIR          = 'data_csv';
STAGE1_CACHE_DIR = 'cache_stage1';
RESULTS_DIR      = 'results';

sw = struct( ...
    'RUN_STAGE1',                false, ... % true = force-recompute Stage 1 for all enabled pairs
    'RUN_STAGE1_AUDIT',          false, ...
    'REBUILD_MC',                false, ...
    'RUN_MC_SANDBOX',            true,  ... % Section 4A: 1-line formulas + 95% CIs
    'RUN_PROTOTYPE_SCORER',      true,  ... % Section 4B: Safety + Hostility prototype scorer
    'RUN_SENSITIVITY_SWEEP',     true,  ... % Section 4C: 54-config Stage 2B sensitivity sweep
    'RUN_COORBITAL_PERSISTENCE', true);     % Section 4D: symmetric Co-Orbital Persistence index

if ~isfolder(STAGE1_CACHE_DIR), mkdir(STAGE1_CACHE_DIR); end
if ~isfolder(RESULTS_DIR),      mkdir(RESULTS_DIR);      end

%% 1. Load & Validate Manifest
opts = detectImportOptions(MANIFEST_FILE, 'Delimiter', ',');
text_cols = {'case_tag', 'archetype', 'target_csv', 'chaser_csv', 't0', 't1'};
for k = 1:numel(text_cols)
    if ismember(text_cols{k}, opts.VariableNames)
        opts = setvartype(opts, text_cols{k}, 'string');
    end
end
manifest = readtable(MANIFEST_FILE, opts);

% Filter enabled rows and guard against duplicate case_tags
manifest = manifest(logical(manifest.enabled), :);
assert(~isempty(manifest), 'No enabled pairs found in %s.', MANIFEST_FILE);
assert(numel(unique(manifest.case_tag)) == height(manifest), ...
    'Duplicate case_tag values detected in %s. Every pair needs a unique case_tag.', MANIFEST_FILE);

n_pairs = height(manifest);
fprintf('Starting batch run on %d enabled pair(s) from %s...\n', n_pairs, MANIFEST_FILE);

%% 2. Execute Pairs Sequentially (Isolated Workspace per Pair)
summary_rows = {};
mc_long_rows = {};
error_rows   = {};
pair_details = struct('case_tag', {}, 'archetype', {}, 'res', {}, ...
    'mc_results', {}, 'sens_tbl', {}, 'extra_scores', {});

t_batch_start = tic;
for p = 1:n_pairs
    row = manifest(p, :);
    tag = strtrim(string(row.case_tag));
    arc = strtrim(string(row.archetype));

    cdef = struct( ...
        'case_tag',   tag, ...
        'archetype',  arc, ...
        'target_csv', resolve_csv_path(row.target_csv, CSV_DIR), ...
        'chaser_csv', resolve_csv_path(row.chaser_csv, CSV_DIR), ...
        'obs_file',   fullfile(STAGE1_CACHE_DIR, sprintf('obs_%s.mat', tag)), ...
        't0',         parse_utc_datetime(row.t0), ...
        't1',         parse_utc_datetime(row.t1), ...
        'dt_step',    minutes(double(row.dt_min)));

    s1_status = "CACHED";
    if sw.RUN_STAGE1 || ~isfile(cdef.obs_file)
        s1_status = "RUNNING_STAGE1";
    end
    fprintf('\n[%3d/%3d] %-24s | %-26s | Stage1=%s\n', p, n_pairs, tag, arc, s1_status);
    t_pair = tic;

    try
        % Verify CSVs exist only if Stage 1 will actually run
        if s1_status == "RUNNING_STAGE1"
            assert(isfile(cdef.target_csv), 'Missing target CSV: %s', cdef.target_csv);
            assert(isfile(cdef.chaser_csv), 'Missing chaser CSV: %s', cdef.chaser_csv);
        end

        out = run_single_pair_isolated(cdef, sw);

        % Save full lightweight outputs (audit_table, full res, mc_results, sens_tbl, extra_scores)
        pair_details(end+1) = struct( ... %#ok<SAGROW>
            'case_tag',     tag, ...
            'archetype',    arc, ...
            'res',          out.res, ...
            'mc_results',   {out.mc_results}, ...
            'sens_tbl',     out.sens_tbl, ...
            'extra_scores', out.extra_scores);

        % Extract one flat summary row for Stage 2B (+ 2C bands & 2D persistence if enabled)
        if ~isempty(out.res)
            summary_rows(end+1, :) = pack_summary_row( ... %#ok<SAGROW>
                tag, arc, out.res, out.sens_tbl, toc(t_pair), out.extra_scores);
        end

        % Extract canonical long-format rows for Stage 2A 1-liners
        mm = out.mc_meta;
        for m_i = 1:numel(out.mc_results)
            mr = out.mc_results{m_i};
            mc_long_rows(end+1, :) = { ... %#ok<SAGROW>
                tag, arc, string(mm.regime), mm.R_slot_km, mm.R_prox_km, mm.W_roll_days, ...
                string(mr.name), mr.det, ...
                mr.ci95(1), mr.ci95(2), mr.rel_ci_half_pct, mr.valid_draw_frac};
        end

        fprintf('   -> Done in %.1f s.\n', toc(t_pair));

    catch ME
        fprintf(2, '   -> [ERROR] %s failed: %s\n', tag, ME.message);
        error_rows(end+1, :) = {tag, arc, string(ME.identifier), string(ME.message)}; %#ok<SAGROW>
    end
end

%% 3. Build Tables & Save Outputs
summary_vars = { ...
    'case_tag', 'archetype', 'regime', 'confirmed_pct', 'confirmed_days', ...
    'min_range_km', 'min_range_ci_lo', 'min_range_ci_hi', ...
    'min_d_mahal_sigma', 'peak_pc', 'time_inside_3sigma_hr', ...
    'time_inside_R_safe_hr', 'peak_leaky_exposure_hr', ...
    'n_tgt_ep', 'n_tgt_sig_ep', 'n_chs_ep', 'n_nearby_chs_ep', ...
    'n_reactive', 'n_approach', 'n_sustainment', 'n_departure', 'n_neutral', 'n_hostile', ...
    'hostile_ep_per_30d', 'weighted_pts_per_30d', 'hostile_share_nearby', ...
    'tgt_resp_frac', 'excess_reactive_per_30d', 'binom_p_value', ...
    'dwell_slot_frac', 'dwell_prox_frac', ...
    'flag_sustained_presence', 'flag_active_maintenance', 'flag_elevated_reactivity', ...
    'sens_hostile_30d_min', 'sens_hostile_30d_max', ...
    'sens_hostile_share_min', 'sens_hostile_share_max', 'runtime_sec', ...
    'peak_pc_upper_bound', 'hostile_ep_per_30d_in_prox', ...
    'p_coinc', 'expected_reactive', 'n_tgt_causal_elig', ...
    'dwell_prox_hr', 'peak_roll_dwell_prox_hr', ...
    'persist_P_sym', 'persist_P_sym_ci_lo', 'persist_P_sym_ci_hi', ...
    'persist_tier', 'persist_f_prox_roll', 'persist_f_slot_roll', ...
    'persist_c_roll', 'persist_r_harm_soft_km', 'persist_orbits_prox', ...
    'geo_slot_P_sym', 'geo_slot_P_sym_ci_lo', 'geo_slot_P_sym_ci_hi', ...
    'geo_slot_tier', 'mutual_plane_deg'};

if isempty(summary_rows)
    summary_tbl = table();
else
    summary_tbl = cell2table(summary_rows, 'VariableNames', summary_vars);
    writetable(summary_tbl, fullfile(RESULTS_DIR, 'batch_summary.csv'));
end

pair_eval_tbl = build_pair_reconciliation(summary_tbl);
if ~isempty(pair_eval_tbl)
    writetable(pair_eval_tbl, fullfile(RESULTS_DIR, 'batch_pair_evaluation.csv'));
end

if isempty(mc_long_rows)
    mc_long_tbl = table();
else
    mc_long_tbl = cell2table(mc_long_rows, 'VariableNames', { ...
        'case_tag', 'archetype', 'regime', 'R_slot_km', 'R_prox_km', 'W_roll_days', ...
        'formula', 'det', 'ci_lo', 'ci_hi', 'rel_ci_half_pct', 'valid_draw_frac'});
    writetable(mc_long_tbl, fullfile(RESULTS_DIR, 'batch_mc_formulas.csv'));
end

if isempty(error_rows)
    error_tbl = table();
else
    error_tbl = cell2table(error_rows, 'VariableNames', {'case_tag', 'archetype', 'error_id', 'message'});
    writetable(error_tbl, fullfile(RESULTS_DIR, 'batch_errors.csv'));
end

save(fullfile(RESULTS_DIR, 'batch_full_results.mat'), ...
    'summary_tbl', 'pair_eval_tbl', 'mc_long_tbl', 'pair_details', 'error_tbl', 'sw');

fprintf('\n========================================================================\n');
fprintf('BATCH COMPLETE in %.1f s | Succeeded: %d/%d | Failed: %d\n', ...
    toc(t_batch_start), numel(pair_details), n_pairs, size(error_rows, 1));
fprintf('Saved outputs to: %s/\n', RESULTS_DIR);
fprintf('========================================================================\n');
if ~isempty(summary_tbl)
    disp(summary_tbl(:, {'case_tag', 'archetype', 'regime', 'min_range_km', ...
        'persist_P_sym', 'persist_tier', 'geo_slot_P_sym', 'geo_slot_tier', ...
        'mutual_plane_deg', 'flag_active_maintenance'}));
end

%% ================= LOCAL HELPERS =================
function out = run_single_pair_isolated(cdef, sw) %#ok<INUSD>
% Inject switches consumed by Section 0 of prototyping_loop.m
BATCH_MODE                = true;                         %#ok<NASGU>
RUN_STAGE1                = sw.RUN_STAGE1;                %#ok<NASGU>
RUN_STAGE1_AUDIT          = sw.RUN_STAGE1_AUDIT;          %#ok<NASGU>
REBUILD_MC                = sw.REBUILD_MC;                %#ok<NASGU>
RUN_MC_SANDBOX            = sw.RUN_MC_SANDBOX;            %#ok<NASGU>
RUN_PROTOTYPE_SCORER      = sw.RUN_PROTOTYPE_SCORER;      %#ok<NASGU>
RUN_SENSITIVITY_SWEEP     = sw.RUN_SENSITIVITY_SWEEP;     %#ok<NASGU>
RUN_COORBITAL_PERSISTENCE = sw.RUN_COORBITAL_PERSISTENCE; %#ok<NASGU>
RUN_BENCHMARK_BATCH       = false;                        %#ok<NASGU>

% Pre-declare outputs so MATLAB's parser treats them as local variables
res          = [];
mc_results   = {};
sens_tbl     = table();
extra_scores = struct();
mc_meta      = struct('regime', "", 'R_slot_km', NaN, 'R_prox_km', NaN, 'W_roll_days', NaN);

% Run prototyping_loop.m inside this function's private workspace
prototyping_loop;

% Return lightweight Stage 2 results only (frees obs & mc when function exits)
out.res          = res;
out.mc_results   = mc_results;
out.sens_tbl     = sens_tbl;
out.extra_scores = extra_scores;
out.mc_meta      = mc_meta;
end

function row = pack_summary_row(tag, arc, res, sens_tbl, elapsed_s, extra_scores)
if nargin < 6 || isempty(extra_scores), extra_scores = struct(); end
sf = res.safety;
sh = res.shadowing;
ar = sh.shadowing_activity_rate;

has_ci = isstruct(sf) && isfield(sf, 'ci95') && isstruct(sf.ci95) && isfield(sf.ci95, 'min_range_km');
if has_ci
    r_lo = sf.ci95.min_range_km(1);
    r_hi = sf.ci95.min_range_km(2);
else
    r_lo = NaN; r_hi = NaN;
end

if ~isempty(sens_tbl)
    s_ep_min = min(sens_tbl.hostile_ep_per_30d);
    s_ep_max = max(sens_tbl.hostile_ep_per_30d);
    s_sh_min = min(sens_tbl.hostile_share);
    s_sh_max = max(sens_tbl.hostile_share);
else
    s_ep_min = NaN; s_ep_max = NaN; s_sh_min = NaN; s_sh_max = NaN;
end

conf_pct = NaN;
if isfield(sf, 'unconfirmed_pct'), conf_pct = 100 - sf.unconfirmed_pct; end
pc_ub = NaN;
if isfield(sf, 'peak_pc_upper_bound'), pc_ub = sf.peak_pc_upper_bound; end
rate_in_prox = NaN;
if isfield(ar, 'hostile_ep_per_30d_in_prox'), rate_in_prox = ar.hostile_ep_per_30d_in_prox; end
peak_roll_hr = NaN;
if isfield(sh, 'peak_roll_dwell_prox_hr'), peak_roll_hr = sh.peak_roll_dwell_prox_hr; end

p_sym = NaN; p_lo = NaN; p_hi = NaN; p_tier = "";
p_fprox = NaN; p_fslot = NaN; p_croll = NaN; p_rharm = NaN; p_orb = NaN;
gs_sym = NaN; gs_lo = NaN; gs_hi = NaN; gs_tier = ""; m_plane = NaN;

if isstruct(extra_scores) && isfield(extra_scores, 'coorbital_persistence') && ...
        isstruct(extra_scores.coorbital_persistence)
    rp      = extra_scores.coorbital_persistence;
    p_sym   = rp.P_sym;
    p_tier  = string(rp.tier);
    p_fprox = rp.f_prox_roll;
    p_fslot = rp.f_slot_roll;
    p_croll = rp.c_roll;
    p_rharm = rp.r_harm_soft_km;
    p_orb   = rp.dwell_prox_orbits;
    if isfield(rp, 'mutual_plane_deg'), m_plane = rp.mutual_plane_deg; end
    if isstruct(rp.ci95) && isfield(rp.ci95, 'P_sym')
        p_lo = rp.ci95.P_sym(1);
        p_hi = rp.ci95.P_sym(2);
    end
    if isfield(rp, 'geo_slot') && isstruct(rp.geo_slot)
        gs      = rp.geo_slot;
        gs_sym  = gs.P_sym;
        gs_tier = string(gs.tier);
        if isstruct(gs.ci95) && isfield(gs.ci95, 'P_sym')
            gs_lo = gs.ci95.P_sym(1);
            gs_hi = gs.ci95.P_sym(2);
        end
    end
end

row = { ...
    tag, arc, string(res.meta.regime), conf_pct, sh.confirmed_days, ...
    sf.min_range_km, r_lo, r_hi, ...
    sf.min_d_mahal_sigma, sf.peak_pc, sf.time_inside_3sigma_hr, ...
    sf.time_inside_R_safe_hr, sf.peak_leaky_exposure_hr, ...
    sh.n_tgt_episodes, sh.n_tgt_sig_episodes, sh.n_chs_episodes, sh.n_nearby_chs_episodes, ...
    sh.n_reactive, sh.n_approach, sh.n_sustainment, sh.n_departure, sh.n_neutral, sh.n_hostile, ...
    ar.hostile_ep_per_30d_confirmed, ar.weighted_pts_per_30d_confirmed, sh.hostile_maneuver_share, ...
    sh.reactive_tgt_response_frac, sh.excess_reactive_per_30d, sh.binom_p_value, ...
    sh.dwell_slot_frac, sh.dwell_prox_frac, ...
    sh.flag_sustained_presence, sh.flag_active_maintenance, sh.flag_elevated_reactivity, ...
    s_ep_min, s_ep_max, s_sh_min, s_sh_max, elapsed_s, ...
    pc_ub, rate_in_prox, sh.p_coinc, sh.expected_reactive, sh.n_tgt_causal_elig, ...
    sh.dwell_prox_hr, peak_roll_hr, ...
    p_sym, p_lo, p_hi, p_tier, p_fprox, p_fslot, p_croll, p_rharm, p_orb, ...
    gs_sym, gs_lo, gs_hi, gs_tier, m_plane};
end

function tbl = build_pair_reconciliation(summary_tbl)
if isempty(summary_tbl) || height(summary_tbl) == 0
    tbl = table();
    return;
end
tags    = string(summary_tbl.case_tag);
is_rev  = endsWith(tags, "_reversed");
fwd_idx = find(~is_rev);
recs    = {};
for i = 1:numel(fwd_idx)
    f     = summary_tbl(fwd_idx(i), :);
    r_idx = find(tags == (string(f.case_tag) + "_reversed"), 1);
    if isempty(r_idx), continue; end
    r = summary_tbl(r_idx, :);
    recs(end+1, :) = { ... %#ok<SAGROW>
        string(f.case_tag), string(f.archetype), string(f.regime), ...
        f.min_range_km, f.min_d_mahal_sigma, ...
        f.persist_P_sym, abs(f.persist_P_sym - r.persist_P_sym), string(f.persist_tier), ...
        f.hostile_ep_per_30d, r.hostile_ep_per_30d, f.hostile_ep_per_30d - r.hostile_ep_per_30d, ...
        f.hostile_share_nearby, r.hostile_share_nearby, f.hostile_share_nearby - r.hostile_share_nearby, ...
        logical(f.flag_active_maintenance), logical(r.flag_active_maintenance), ...
        f.geo_slot_P_sym, abs(f.geo_slot_P_sym - r.geo_slot_P_sym), string(f.geo_slot_tier), ...
        f.mutual_plane_deg};
end
if isempty(recs)
    tbl = table();
else
    tbl = cell2table(recs, 'VariableNames', { ...
        'base_pair', 'archetype', 'regime', 'min_range_km', 'min_d_mahal_sigma', ...
        'persist_P_sym', 'persist_sym_err', 'persist_tier', ...
        'fwd_hostile_30d', 'rev_hostile_30d', 'delta_hostile_30d', ...
        'fwd_share', 'rev_share', 'delta_share', 'fwd_flag_maint', 'rev_flag_maint', ...
        'geo_slot_P_sym', 'geo_slot_sym_err', 'geo_slot_tier', 'mutual_plane_deg'});
end
end

function p = resolve_csv_path(raw_path, csv_dir)
    raw_path = char(strtrim(string(raw_path)));
    if isfile(raw_path)
        p = raw_path;
    else
        p = fullfile(csv_dir, raw_path);
    end
end

function dt = parse_utc_datetime(val)
    if isdatetime(val)
        dt = val;
        if isempty(dt.TimeZone), dt.TimeZone = 'UTC'; else, dt = datetime(dt, 'TimeZone', 'UTC'); end
    else
        s  = strip(strtrim(string(val)), 'right', 'Z');
        dt = datetime(s, 'TimeZone', 'UTC');
    end
end