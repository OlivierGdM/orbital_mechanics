function out = compute_gauss(keplerian_0, time, mu)
    %{Function that provides the trajectory and ground track of a satellite 
    % given its body of reference and the initial condition. 
    % 
    % In: 
    % keplerian_0 -- initial position in column vector keplerian coordinates [sm_axis; eccentricity; inclination; raan; arg_pericentre; position]
    % time -- linspace of calculated instants
    % mu -- planetary constant
    %
    % Out : List of keplerian coordinates written vertically [sm_axis; eccentricity; inclination; raan; arg_pericentre; position],
    %       with each column as an instant
    %}

    % Gauss equations
    function kepler_p = ode_gauss(~, kepler, mu)
        a = kepler(1);
        e = kepler(2);
        % inc = kepler(3); 
        % raan = kepler(4); 
        % arg_peri = kepler(5);
        pos = kepler(6);

        h = sqrt(mu*a*(1 - e^2));

        pos_p = mu^2 * (1 + e*cos(pos))^2 / (h^3);

        kepler_p = [0; 0; 0; 0; 0; pos_p];
    end

    % Integrate the differential equation
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, keplerian] = ode113(@(t, y) ode_gauss(t, y, mu), time, keplerian_0, options);

    out = keplerian';
end