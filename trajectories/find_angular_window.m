function [angle_1, angle_2, transfer_time_1, transfer_time_2] = find_angular_window(id_asteroid, body_1, body_2)
    % find_angular_window - Function that gives a rough estimation of the angle between [Sun, id_asteroid) and [Sun, body_1) and the angle between [Sun, id_asteroid) and 
    %                       [Sun, body_2) at the time of departure for a transfer from asteroid to body_2 with a gravity assist around body_1.
    %                       We approximate the trajectories of the bodies into circular orbits, and compute the angles for a Hohmann transfers.
    %
    % PROTOTYPE:
    % [angle_1, angle_2] = find_angular_window(id_asteroid, body_1, body_2);
    %
    % INPUT:
    % id_asteroid [1] - Integer id of the asteroid departed from
    % body_1 [1] - Integer id of the planet used for the gravity assist 
    % body_2 [1] - Integer id of the planet arrived to
    %
    % OUTPUT:
    % angule_1 [1] - Angle between [Sun, id_asteroid) and [Sun, body_1)
    % angule_2 [1] - Angle between [Sun, id_asteroid) and [Sun, body_2)
    % transfer_time_1 [1] - Rough transfer time from asteroid to body_1
    % transfer_time_1 [1] - Rough transfer time from body_1 to body_2
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-12-13: First version

    mjd2000 = 10000;

    [~, mu_Sun] = uplanet(mjd2000, body_2);

    % Calculate mean positions
    cartesian_1 = compute_asteroid_cartesian(id_asteroid, mjd2000, 1, 1000);
    cartesian_2 = compute_planet_cartesian(body_1, mjd2000, 1, 1000);
    cartesian_3 = compute_planet_cartesian(body_2, mjd2000, 1, 1000);

    avg_radius_1 = mean(vecnorm(cartesian_1(1:3, :), 2));
    avg_radius_2 = mean(vecnorm(cartesian_2(1:3, :), 2));
    avg_radius_3 = mean(vecnorm(cartesian_3(1:3, :), 2));

    % Calculate transfer times for the two Hohmann transfers
    transfer_sm_axis_1 = (avg_radius_1 + avg_radius_2) /2;
    transfer_time_1 = pi * sqrt(transfer_sm_axis_1^3 / mu_Sun);
    transfer_sm_axis_2 = (avg_radius_2 + avg_radius_3) /2;
    transfer_time_2 = pi * sqrt(transfer_sm_axis_2^3 / mu_Sun);

    % Calculate periods of body_1 and body_2
    period_2 = 2 * pi / sqrt(mu_Sun / avg_radius_2^3);
    period_3 = 2 * pi / sqrt(mu_Sun / avg_radius_3^3);

    % Find the corresponding angles at departure time
    raw_angle_1 = pi - pi * transfer_time_1/period_2;
    raw_angle_2 = 2*pi - pi * (transfer_time_2 + transfer_time_1) / period_3;

    angle_1 = atan2(sin(raw_angle_1), cos(raw_angle_1));
    angle_2 = atan2(sin(raw_angle_2), cos(raw_angle_2));
end