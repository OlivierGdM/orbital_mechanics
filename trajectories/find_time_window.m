function possible_departures = find_time_window(id_asteroid, body_1, body_2, angular_precision, time_span, flight_angle_1, flight_angle_2)
    % find_time_window - Function that gives a list of dates when the departure asteroid, body_1 and body_2 are roughly favorably aligned at angles wich 
    %                    allow for a good transfer form asteroid to body_2 via a gravity assist around body_1.
    % 
    % PROTOTYPE:
    % possible_departures [1xN] = find_time_window(id_asteroid, body_1, body_2);
    %
    % INPUT:
    % id_asteroid [1]       - Integer id of the asteroid departed from
    % body_1 [1]            - Integer id of the planet used for the gravity assist 
    % body_2 [1]            - Integer id of the planet arrived to
    % angular_precision [1] - Aperture of the angular window for body_1 and body_2 with regards to id_asteroid to accept a position as a valid departure position [rad]
    % time_span [1xN]       - List of times for which to calculate positions in mjd2000 format [T]
    % flight_angle_1 [1] - Flight angle traveled between asteroid and body_1 [rad]
    % flight_angle_2 [1] - Flight angle traveled between body_1 and body_2 [rad]
    % 
    % OUTPUT:
    % possible_departures [1xN] - List of booleans corresponding to times at which the bodies are favorably aligned for a transfer
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-12-13: First version

    [ref_angle_1, ref_angle_2, ~] = find_angular_window(id_asteroid, body_1, body_2, flight_angle_1, flight_angle_2);

    possible_departures = false(size(time_span));

    for k = 1:size(time_span, 2)

        date = time_span(k);

        % [a e i Om om theta]
        [keplerian_1, ~] = ephAsteroids(date, id_asteroid);
        [keplerian_2, ~] = uplanet(date, body_1);
        [keplerian_3, ~] = uplanet(date, body_2);

        % Angles calculated by projecting the angles on the ecliptic plane, using the cotangent formula
        raw_angle_1 =  keplerian_2(4) + atan2(cos(keplerian_2(3))*sin(keplerian_2(5) + keplerian_2(6)), cos(keplerian_2(5) + keplerian_2(6))) ...
                     -(keplerian_1(4) + atan2(cos(keplerian_1(3))*sin(keplerian_1(5) + keplerian_1(6)), cos(keplerian_1(5) + keplerian_1(6))));

        raw_angle_2 =  keplerian_3(4) + atan2(cos(keplerian_3(3))*sin(keplerian_3(5) + keplerian_3(6)), cos(keplerian_3(5) + keplerian_3(6))) ...
                     -(keplerian_1(4) + atan2(cos(keplerian_1(3))*sin(keplerian_1(5) + keplerian_1(6)), cos(keplerian_1(5) + keplerian_1(6))));

        angle_1 = atan2(sin(raw_angle_1), cos(raw_angle_1));
        angle_2 = atan2(sin(raw_angle_2), cos(raw_angle_2));
    
        possible_departures(k) = (abs(atan2(sin(angle_1 - ref_angle_1), cos(angle_1 - ref_angle_1))) < angular_precision) ...
                               & (abs(atan2(sin(angle_2 - ref_angle_2), cos(angle_2 - ref_angle_2))) < angular_precision);
    end
end