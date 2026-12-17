function [cartesian, time] = compute_asteroid_cartesian(id, options)
    % compute_asteroid_cartesian - Function that returns cartesian coordinates from the ephemerides of an asteroid
    %
    % PROTOTYPE:
    % cartesian_asteroid = compute_asteroid_cartesian(id_asteroid, mjd2000=t0, periods=2, iterations_per_period=5000);
    % cartesian_asteroid = compute_asteroid_cartesian(id_asteroid,time_vector=time);
    %
    % INPUT:
    % id [1]                    - Integer id of the studied asteroid
    % Name-Value Arguments:
    %   mjd2000 [1]               - Starting date in MJD2000 format (default 0)
    %   periods [1]               - Number of periods to calculate (default 1)
    %   iterations_per_period [1] - Number of instants per period to appear in the time segment [T^-1 (s^-1)] (default 10000)
    %   time_vector [1xN]         - Instants in mjd2000 format at which to calculate the ephemerides (overwrites mjd2000, periods, and iterations_per_period)
    %
    % OUTPUT:
    % cartesian [6xN] - List of cartesian coordinates of the asteroid, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    % time [1xN]      - Evenly spaced instants starting at mjd2000 for the number of periods selected
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version
    arguments
        id (1, 1) double {mustBeInteger}
        options.mjd2000 (1, 1) double = 0
        options.periods (1, 1) double = 1
        options.iterations_per_period (1, 1) double = 10000
        options.time_vector (1, :) double = []
    end

    mu_Sun = astroConstants(4);

    if ~isempty(options.time_vector)
        time = options.time_vector;
    else
        kepler_0 = ephAsteroids(options.mjd2000, id);
        period = 2 * pi / sqrt(mu_Sun / kepler_0(1)^3); % s
        time = linspace(options.mjd2000, options.mjd2000 + options.periods * period / 24 / 3600, options.periods * options.iterations_per_period);
    end

    kepler = zeros([size(time, 2), 6]);
    for k = 1:size(kepler, 1)
        kepler(k, :) = ephAsteroids(time(k), id);
    end

    cartesian = kepler2cartesian(kepler', mu_Sun);
end