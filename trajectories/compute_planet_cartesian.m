function [cartesian, time] = compute_planet_cartesian(body, options)
    % compute_planet_cartesian - Function that returns cartesian coordinates from the ephemerides of a planet
    %
    % PROTOTYPE:
    % cartesian_planet = compute_planet_cartesian(id_planet, mjd2000=t0, periods=2, iterations_per_period=5000);
    % cartesian_planet = compute_planet_cartesian(id_planet, time_vector=time);
    %
    % INPUT:
    % body [1]                  - Integer id of the studied body
    % Name-Value Arguments:
    %   mjd2000 [1]               - Starting date in MJD2000 format (default: 0)
    %   periods [1]               - Number of periods to calculate (default: 1)
    %   iterations_per_period [1] - Number of instants per period to appear in the time segment (default: 10000)
    %   time_vector [1xN]         - Instants in mjd2000 format at which to calculate the ephemerides (overwrites mjd2000, periods, and iterations_per_period)
    %
    % OUTPUT:
    % cartesian [6xN] - List of cartesian coordinates of the body, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    % time [1xN]      - Evenly spaced instants starting at mjd2000 for the number of periods selected
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version
    arguments
        body (1, 1) double {mustBeInteger}
        options.mjd2000 (1, 1) double = 0
        options.periods (1, 1) double = 1
        options.iterations_per_period (1, 1) double = 10000
        options.time_vector (1, :) double = []
    end

    if ~isempty(options.time_vector)
        time = options.time_vector;
        [~, mu_Sun] = uplanet(time(1), body);
    else
        [kepler_0, mu_Sun] = uplanet(options.mjd2000, body);
        period = 2 * pi / sqrt(mu_Sun / kepler_0(1)^3); % s
        time = linspace(options.mjd2000, options.mjd2000 + options.periods * period / 24 / 3600, options.periods * options.iterations_per_period);
    end

    kepler = zeros([size(time, 2), 6]);
    for k = 1:size(kepler, 1)
        kepler(k, :) = uplanet(time(k), body);
    end

    cartesian = kepler2cartesian(kepler', mu_Sun);
end