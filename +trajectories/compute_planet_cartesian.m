function [cartesian, time] = compute_planet_cartesian(body, mjd2000, periods, iterations_per_period)
    arguments
        body (1, 1) double {mustBeInteger}
        mjd2000 (1, 1) double
        periods (1, 1) double = 1
        iterations_per_period (1, 1) double = 10000
    end

    [kepler_0, mu_Sun] = om_functions.uplanet(mjd2000, body);
    period = 2 * pi / sqrt(mu_Sun / kepler_0(1)^3); % s
    time = linspace(mjd2000, mjd2000 + periods*period /24 /3600, periods*iterations_per_period);

    kepler = zeros([size(time, 2), size(kepler_0, 2)]);
    for k = 1:size(kepler, 1)
        kepler(k, :) = om_functions.uplanet(time(k), body);
    end

    cartesian = general_functions.kepler2cartesian(kepler', mu_Sun);
end