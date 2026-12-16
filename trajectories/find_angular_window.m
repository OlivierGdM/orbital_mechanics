function [angle_1, angle_2, transfer_time_1, transfer_time_2] = find_angular_window(id_asteroid, body_1, body_2, flight_angle_1, flight_angle_2)
    % find_angular_window - Function that gives a rough estimation of the angle between [Sun, id_asteroid) and [Sun, body_1) and the angle between [Sun, id_asteroid) and 
    %                       [Sun, body_2) at the time of departure for a transfer from asteroid to body_2 with a gravity assist around body_1.
    %                       We approximate the trajectories of the bodies into circular orbits, and compute the angles for a Hohmann transfers.
    %
    % PROTOTYPE:
    % [angle_1, angle_2] = find_angular_window(id_asteroid, body_1, body_2, pi, pi);
    %
    % INPUT:
    % id_asteroid [1]    - Integer id of the asteroid departed from
    % body_1 [1]         - Integer id of the planet used for the gravity assist 
    % body_2 [1]         - Integer id of the planet arrived to
    % flight_angle_1 [1] - Flight angle traveled between asteroid and body_1 [rad]
    % flight_angle_2 [1] - Flight angle traveled between body_1 and body_2 [rad]
    % 
    % OUTPUT:
    % angule_1 [1]        - Angle between [Sun, id_asteroid) and [Sun, body_1) at initial time [rad]
    % angule_2 [1]        - Angle between [Sun, id_asteroid) and [Sun, body_2) at initial time [rad]
    % transfer_time_1 [1] - Rough transfer time from asteroid to body_1
    % transfer_time_1 [1] - Rough transfer time from body_1 to body_2
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-12-13: First version

    mjd2000 = 10000;
    [keplerian_1, ~]      = ephAsteroids(mjd2000, id_asteroid);
    [keplerian_2, mu_sun] = uplanet(mjd2000, body_1);
    [keplerian_3, ~]      = uplanet(mjd2000, body_2);

    sm_axis_1 = keplerian_1(1);
    sm_axis_2 = keplerian_2(1);
    sm_axis_3 = keplerian_3(1);
    

    % Calculate transfer times for the two Hohmann transfers
    transfer_sm_axis_1 = (sm_axis_1 + sm_axis_2) /2;
    transfer_time_1 = flight_angle_1 * sqrt(transfer_sm_axis_1^3 / mu_sun);
    transfer_sm_axis_2 = (sm_axis_2 + sm_axis_3) /2;
    transfer_time_2 = flight_angle_2 * sqrt(transfer_sm_axis_2^3 / mu_sun);

    % Calculate periods of body_1 and body_2
    period_2 = 2*pi * sqrt(sm_axis_2^3 / mu_sun);
    period_3 = 2*pi * sqrt(sm_axis_3^3 / mu_sun);

    % Find the corresponding angles at departure time
    raw_angle_1 = flight_angle_1                  - 2*pi * transfer_time_1/period_2;
    raw_angle_2 = flight_angle_1 + flight_angle_2 - 2*pi * (transfer_time_1 + transfer_time_2) / period_3;

    angle_1 = atan2(sin(raw_angle_1), cos(raw_angle_1));
    angle_2 = atan2(sin(raw_angle_2), cos(raw_angle_2));
end