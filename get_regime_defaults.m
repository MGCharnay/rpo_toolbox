function def = get_regime_defaults(a_med_m, regime_override)
% GET_REGIME_DEFAULTS  Shared Stage 2 regime parameter table (GEO / MEO / LEO)
% consumed by cluster_maneuver_episodes, score_rpo_prototype,
% score_coorbital_persistence, and prototyping_loop.
%
% Inputs:
%   a_med_m         : Median semi-major axis in meters ([] if regime_override given)
%   regime_override : Optional "GEO" | "MEO" | "LEO" string

if nargin < 1, a_med_m = []; end
if nargin < 2, regime_override = ""; end

has_a        = ~isempty(a_med_m) && isfinite(a_med_m) && (a_med_m > 0);
has_override = ~isempty(regime_override) && ...
    ~all(ismissing(string(regime_override))) && ...
    strlength(string(regime_override)) > 0;

if has_override
    regime = upper(string(regime_override));
elseif has_a
    if a_med_m >= 35000e3
        regime = "GEO";
    elseif a_med_m >= 10000e3
        regime = "MEO";
    else
        regime = "LEO";
    end
else
    regime = "GEO";
end

def = struct();
def.regime = regime;

if regime == "GEO"
    def.sigma_r_m              = [300, 2500, 500];       % [R, I, C] 1-sigma (m)
    def.sigma_a_m              = 80.0;                   % Semi-major axis 1-sigma (m)
    def.cf_horizon_days        = 5.0;
    def.R_safe_scale_m         = 25e3;                   % Collision safety scale (m)
    def.V_crit_ms              = 1.5;                    % Hill-frame speed ref (m/s)
    def.R_slot_m               = 42164e3 * deg2rad(0.1); % Fixed nominal ITU +/-0.1 deg (73.59 km)
    def.R_prox_m               = 250e3;                  % ~0.34 deg RF beamwidth (m)
    def.cluster_gap_hr         = 18.0;
    def.min_react_lag_hr       = 4.0;
    def.react_win_hr           = 48.0;
    def.min_close_gain_m       = 10e3;
    def.min_drift_red_ms       = 0.10;
    def.tgt_min_da_m           = 500.0;
    def.W_roll_days            = 7.0;
    def.gap_grid_hr            = [12.0, 18.0, 24.0];
    def.react_grid_hr          = [24.0, 48.0, 72.0];
    def.sigma_soft_km          = 2.5;                    % 1/r softening floor matching GEO along-track sigma (km)
    def.pres_roll_frac         = 0.50;                   % >= 84 hr inside R_prox in any 7-day window (T1)
    def.slot_roll_frac         = 0.50;                   % >= 84 hr inside R_slot in any 7-day window (T2)
    def.flag_active_ep_min     = 2;
    def.flag_active_share_min  = 0.25;
    def.flag_reactive_min      = 2;
    def.flag_reactive_p_max    = 0.10;
    def.geo_slot_max_plane_deg = 5.0;                    % Max mutual plane angle for GEO 2D slot tiering (deg)
elseif regime == "MEO"
    def.sigma_r_m              = [300, 2000, 400];
    def.sigma_a_m              = 50.0;
    def.cf_horizon_days        = 2.0;
    def.R_safe_scale_m         = 10e3;
    def.V_crit_ms              = 10.0;
    def.R_slot_m               = 25e3;
    def.R_prox_m               = 100e3;
    def.cluster_gap_hr         = 6.0;
    def.min_react_lag_hr       = 1.5;
    def.react_win_hr           = 24.0;
    def.min_close_gain_m       = 5e3;
    def.min_drift_red_ms       = 0.25;
    def.tgt_min_da_m           = 400.0;
    def.W_roll_days            = 2.0;
    def.gap_grid_hr            = [4.0, 6.0, 9.0];
    def.react_grid_hr          = [12.0, 24.0, 36.0];
    def.sigma_soft_km          = 2.0;
    def.pres_roll_frac         = 0.50;                   % >= 24 hr inside R_prox in any 2-day window (T1)
    def.slot_roll_frac         = 0.50;                   % >= 24 hr inside R_slot in any 2-day window (T2)
    def.flag_active_ep_min     = 2;
    def.flag_active_share_min  = 0.25;
    def.flag_reactive_min      = 2;
    def.flag_reactive_p_max    = 0.10;
    def.geo_slot_max_plane_deg = NaN;
else
    def.sigma_r_m              = [200, 1500, 300];
    def.sigma_a_m              = 25.0;
    def.cf_horizon_days        = 0.75;
    def.R_safe_scale_m         = 5e3;
    def.V_crit_ms              = 25.0;
    def.R_slot_m               = 5e3;
    def.R_prox_m               = 25e3;
    def.cluster_gap_hr         = 2.5;
    def.min_react_lag_hr       = 0.5;
    def.react_win_hr           = 12.0;
    def.min_close_gain_m       = 2e3;
    def.min_drift_red_ms       = 0.50;
    def.tgt_min_da_m           = 250.0;
    def.W_roll_days            = 1.0;
    def.gap_grid_hr            = [2.0, 2.5, 3.0];
    def.react_grid_hr          = [6.0, 12.0, 18.0];
    def.sigma_soft_km          = 1.5;
    def.pres_roll_frac         = 0.50;                   % >= 12 hr inside R_prox in any 1-day window (T1)
    def.slot_roll_frac         = 0.50;                   % >= 12 hr inside R_slot in any 1-day window (T2)
    def.flag_active_ep_min     = 2;
    def.flag_active_share_min  = 0.25;
    def.flag_reactive_min      = 2;
    def.flag_reactive_p_max    = 0.10;
    def.geo_slot_max_plane_deg = NaN;
end
end