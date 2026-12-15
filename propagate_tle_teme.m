function [r_icrf, v_icrf, tle_struct] = propagate_tle_teme(tle_input, times_utc)
% PROPAGATE_TLE_TEME Propagate one or more TLEs to UTC timestamp(s) in ICRF (GCRF).
%
%   [r_icrf, v_icrf, tle_struct] = propagate_tle_teme(tle_input)
%   [r_icrf, v_icrf, tle_struct] = propagate_tle_teme(tle_input, times_utc)
%
%   NOTE: Function name is preserved for backward compatibility. States are
%   propagated directly into MATLAB's 'inertial' (ICRF/GCRF) frame to eliminate
%   manual ITRF->PEF->TEME EOP round-trip risk and TEME-of-date precession.

tle_struct = normalize_tle_input(tle_input);
num_sc = numel(tle_struct);

if nargin < 2 || isempty(times_utc)
    assert(num_sc == 1, ...
        'times_utc must be provided when propagating multiple TLE structs.');
    times_utc = tle_struct.Epoch;
end

if ~isdatetime(times_utc)
    times_utc = datetime(times_utc, 'TimeZone', 'UTC');
else
    times_utc.TimeZone = 'UTC';
end
times_utc = times_utc(:);
n_req = numel(times_utc);

% propagateOrbit requires strictly increasing times: fast-path already-sorted grids
if n_req > 1 && ~issorted(times_utc, 'strictascend')
    [times_u, ~, inv_idx] = unique(times_utc);
    needs_remap = true;
else
    times_u = times_utc;
    needs_remap = false;
end
n_u = numel(times_u);

% Match TimeZone property expected by propagateOrbit for this MATLAB release
times_prop = times_u;
if isempty(tle_struct(1).Epoch.TimeZone)
    times_prop.TimeZone = ''; % Keeps UTC clock values while matching unzoned Epoch
end

% Propagate directly in ICRF ('inertial') — falls back to per-TLE loop if needed
if num_sc == 1
    [r_u, v_u] = propagateOrbit(times_prop, tle_struct, ...
        'OutputCoordinateFrame', 'inertial');
    r_u = reshape(r_u, 3, n_u);
    v_u = reshape(v_u, 3, n_u);
else
    try
        [r_u, v_u] = propagateOrbit(times_prop, tle_struct, ...
            'OutputCoordinateFrame', 'inertial');
        r_u = reshape(r_u, 3, n_u, num_sc);
        v_u = reshape(v_u, 3, n_u, num_sc);
    catch
        r_u = zeros(3, n_u, num_sc);
        v_u = zeros(3, n_u, num_sc);
        for s = 1:num_sc
            [rs, vs] = propagateOrbit(times_prop, tle_struct(s), ...
                'OutputCoordinateFrame', 'inertial');
            r_u(:, :, s) = reshape(rs, 3, n_u);
            v_u(:, :, s) = reshape(vs, 3, n_u);
        end
    end
end

if needs_remap
    if num_sc == 1
        r_icrf = r_u(:, inv_idx);
        v_icrf = v_u(:, inv_idx);
    else
        r_icrf = r_u(:, inv_idx, :);
        v_icrf = v_u(:, inv_idx, :);
    end
else
    r_icrf = r_u;
    v_icrf = v_u;
end
end

%% --- Local Helpers ---

function tle_struct = normalize_tle_input(tle_input)
    if isstruct(tle_input) && isvector(tle_input) && ~isempty(tle_input) && isfield(tle_input, 'Epoch')
        tle_struct = tle_input(:).';
        return;
    end

    if istable(tle_input)
        assert(height(tle_input) == 1 && ...
            all(ismember({'TLE_LINE1', 'TLE_LINE2'}, tle_input.Properties.VariableNames)), ...
            'Table TLE input must be a 1-row table with TLE_LINE1 and TLE_LINE2 columns.');
        line1 = string(tle_input.TLE_LINE1(1));
        line2 = string(tle_input.TLE_LINE2(1));
    elseif isstring(tle_input) || iscellstr(tle_input)
        lines = strtrim(string(tle_input(:)));
        lines = lines(strlength(lines) > 0);
        assert(numel(lines) == 2 || numel(lines) == 3, ...
            'String/cell TLE input must contain 2 lines ([line1, line2]) or 3 lines ([line0, line1, line2]).');
        line1 = lines(end - 1);
        line2 = lines(end);
    else
        error('propagate_tle_teme:InvalidTLEInput', ...
            'Unsupported TLE input type "%s". Pass a tleread struct (or struct array), [line1, line2], or 1-row CSV table.', ...
            class(tle_input));
    end

    temp_file = [tempname, '.tle'];
    cleanup_obj = onCleanup(@() delete_if_exists(temp_file)); %#ok<NASGU>

    fid = fopen(temp_file, 'w');
    assert(fid ~= -1, 'Failed to create temporary TLE file "%s".', temp_file);
    fprintf(fid, '%s\n%s\n', strtrim(line1), strtrim(line2));
    fclose(fid);

    tle_struct = tleread(temp_file);
end

function delete_if_exists(filepath)
    if isfile(filepath)
        delete(filepath);
    end
end