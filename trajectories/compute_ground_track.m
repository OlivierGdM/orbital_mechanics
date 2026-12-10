function [alpha, delta, latitude, longitude] = compute_ground_track(cartesian, greenwich_alpha_0, time, omega)
    % compute_ground_track - Function that provides the trajectory and ground track of a satellite given its body of reference and the initial condition.
    %
    % PROTOTYPE:
    % keplerian_unperturbed = compute_gauss(keplerian_0, time, mu_E, J_2E, R_E, surface_mass, c_D, omega_E);
    %
    % INPUT:
    % cartesian [6xN]       - List of cartesian coordinates of the body, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    % greenwich_alpha_0 [1] - Initial right ascension of the greenwich meridian [rad]
    % time [1xN]            - Evenly spaced instants at which to calculate the ground projection [T]
    % omega [1]             - Angular velocity [rad/s]
    %
    % OUTPUT:
    % alpha [1xN]       - List of right ascensions [rad]
    % delta [1xN]       - List of declinations [rad]
    % latitude [1xN]    - List of latitudes [deg]
    % longitude [1xN]   - List of longitudes [deg]
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version
    
    % Convert to right ascension and declination in rad
    r = vecnorm(cartesian(1:3, :));
    lmn = cartesian(1:3, :) ./ r;
    delta = asin(lmn(3, :));
    alpha = atan2(lmn(2, :), lmn(1, :));
    
    % Convert to latitude longitude in deg
    greenwich_alpha = omega * (time - time(1)) + greenwich_alpha_0;
    
    latitude = mod(rad2deg(delta) + 90, 180) - 90;
    longitude = mod(rad2deg(alpha - greenwich_alpha) + 180, 360) - 180;
end