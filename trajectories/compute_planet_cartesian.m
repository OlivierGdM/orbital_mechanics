function [cartesian, time] = compute_planet_cartesian(body, mjd2000, periods, iterations_per_period)
    % compute_planet_cartesian - Function that returns cartesian coordinates from the ephemerides of a planet
    %
    % PROTOTYPE:
    % compute_planet_cartesian = compute_asteroid_cartesian(id_planet, mjd2000, periods, iterations_per_period);
    %
    % INPUT:
    % body [1]                  - Integer id of the studied body
    % mjd2000 [1]               - Starting date in MJD2000 format
    % periods [1]               - Number of periods to calculate
    % iterations_per_period [1] - Number of instants per period to appear in the time segment [T^-1 (s^-1)]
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
        mjd2000 (1, 1) double
        periods (1, 1) double = 1
        iterations_per_period (1, 1) double = 10000
    end

    [kepler_0, mu_Sun] = uplanet(mjd2000, body);
    period = 2 * pi / sqrt(mu_Sun / kepler_0(1)^3); % s
    time = linspace(mjd2000, mjd2000 + periods*period /24 /3600, periods*iterations_per_period);

    kepler = zeros([size(time, 2), size(kepler_0, 2)]);
    for k = 1:size(kepler, 1)
        kepler(k, :) = uplanet(time(k), body);
    end

    cartesian = kepler2cartesian(kepler', mu_Sun);
end