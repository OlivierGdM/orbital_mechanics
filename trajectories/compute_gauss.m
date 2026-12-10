function out = compute_gauss(keplerian_0, time, mu)
    % compute_gaus - Function that propagates the trajectory of an object in keplerian elements using gauss' equations without perturbations
    %
    % PROTOTYPE:
    % keplerian_unperturbed = compute_gauss(keplerian_0, time, mu_E, J_2E, R_E, surface_mass, c_D, omega_E);
    %
    % INPUT:
    % kepler [6]       - List of keplerian elements coordinates, with each column being a coordinate vector 
    %                    [sm_axis; eccentricity; inclination; raan; arg_pericentre; position], [L; 0; rad; rad; rad; rad]
    % time [1xN]       - Evenly spaced instants at which to calculate the position [T]
    % mu [1]           - Gravitational parameter of the body [L^3/T^2]
    %
    % OUTPUT:
    % kepler [6xN] - List of keplerian elements coordinates, with each column being a coordinate vector 
    %                [sm_axis; eccentricity; inclination; raan; arg_pericentre; position], [L; 0; rad; rad; rad; rad]
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version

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