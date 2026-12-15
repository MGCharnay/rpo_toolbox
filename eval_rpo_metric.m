function r = eval_rpo_metric(mc, fn, name, alpha)
% EVAL_RPO_METRIC  Evaluates a vectorized @(s) metric across mc.nom and mc,
% returning deterministic value, unbiased conditional 95% CI over finite draws,
% relative CI half-width, and valid_draw_frac (e.g., P(dwell > 0)).

if nargin < 3 || isempty(name),  name  = 'Metric'; end
if nargin < 4 || isempty(alpha), alpha = 0.05;     end

det_val = fn(mc.nom);
if numel(det_val) > 1
    det_val = det_val(1);
end
samples = fn(mc);
samples = samples(:);

n_total = numel(samples);
fin     = isfinite(samples);
vals    = sort(samples(fin));
n_valid = numel(vals);

if n_total > 0
    valid_draw_frac = n_valid / n_total;
else
    valid_draw_frac = NaN;
end

if n_valid == 0
    ci      = [NaN, NaN];
    m_val   = NaN;
    med_val = NaN;
    s_val   = NaN;
elseif n_valid == 1
    ci      = [vals(1), vals(1)];
    m_val   = vals(1);
    med_val = vals(1);
    s_val   = 0.0;
else
    p_grid  = ((0.5:1:(n_valid - 0.5)) / n_valid).';
    q       = interp1(p_grid, vals, [alpha / 2, 1 - alpha / 2], 'linear', 'extrap');
    ci      = [max(vals(1), min(vals(end), q(1))), max(vals(1), min(vals(end), q(2)))];
    m_val   = mean(vals, 'omitnan');
    med_val = median(vals, 'omitnan');
    s_val   = std(vals, 0, 'omitnan');
end

if all(isfinite(ci)) && isfinite(det_val) && abs(det_val) > 0
    rel_ci_half_pct = 100.0 * (0.5 * (ci(2) - ci(1))) / abs(det_val);
elseif all(isfinite(ci)) && isnan(det_val) && isfinite(med_val) && abs(med_val) > 0
    rel_ci_half_pct = 100.0 * (0.5 * (ci(2) - ci(1))) / abs(med_val);
else
    rel_ci_half_pct = NaN;
end

r = struct( ...
    'name',            char(name), ...
    'det',             det_val, ...
    'ci95',            ci, ...
    'rel_ci_half_pct', rel_ci_half_pct, ...
    'mean',            m_val, ...
    'median',          med_val, ...
    'std',             s_val, ...
    'valid_draw_frac', valid_draw_frac, ...
    'n_valid_draws',   n_valid, ...
    'n_total_draws',   n_total, ...
    'samples',         samples);
end