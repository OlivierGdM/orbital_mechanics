function stability_map = compute_stability_map(sm_axis_window, inclination_window, eccentricity, time, mu, J_2, R,surface_mass, cD, We, element_id)
    % compute_stability_map - Function that returns Array of maximum deviation from the initial value of the studied keplerian element, for initial 
    %                         conditions given in sm_axis_window and inclination_window, with corresponding indexes
    %
    % PROTOTYPE:
    % eccentricity_variation = compute_stability_map(sm_axis_window, inclination_window, keplerian_0(2), time_long, mu_E, J_2E, R_E, surface_mass, c_D, omega_E,  2);
    % inclination_variation = compute_stability_map(sm_axis_window, inclination_window, keplerian_0(2), time_long, mu_E, J_2E, R_E, surface_mass, c_D, omega_E, 3);
    %
    % INPUT:
    % sm_axis_window [1xN]      - Row vector of initial semi-major axis values (variations of initial value) [km]
    % inclination_window [1xN]  - Row vector of initial inclination values (variations of initial value) [rad]
    % eccentricity [1]          - Initial excentricity of the nominal trajectory 
    % time [1xN]                - Evenly spaced instants at which to calculate the position [T]
    % mu [1]                    - Gravitational parameter of the body [L^3/T^2]
    % J_2 [1]                   - Earth's gravitational field constant 
    % R [1]                     - Earth's mean radius [L]
    % surface_mass [1]          - Area over mass ratio [L^2/M]
    % cD [1]                    - Coefficient of drag 
    % We [1]                    - Earth's rotation angular velocity [rad/s]
    % element_id [1]            - Index of the keplerian element in the vector [sm_axis; eccentricity; inclination; raan; arg_pericentre; position]
    %
    % OUTPUT:
    % stability_map [NxN]       - Array of maximum deviation from the initial value of the studied keplerian element, for initial conditions given in sm_axis_window
    %                             and inclination_window, with corresponding indexes [%]
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version
    arguments
        sm_axis_window
        inclination_window
        eccentricity
        time
        mu
        J_2
        R
        surface_mass
        cD
        We
        element_id
    end
    
    stability_map = nan([size(inclination_window, 2), size(sm_axis_window, 2)]);

    for k = 1:size(sm_axis_window, 2) % Abscissa
        for l = 1:size(inclination_window, 2) % Ordinate

            periapsis = sm_axis_window(k) * (1 - eccentricity);

            % Propagate the trajectories only for valid orbits
            if R < periapsis % Orbit that doesn't crash into the ground

                % kepler = [sm_axis; eccentricity; inclination; raan; arg_pericentre; position];
                keplerian_0 = [sm_axis_window(k); eccentricity; inclination_window(l); 0; 0; 0];
                keplerian_perturbed = compute_gauss_perturbed(keplerian_0, time, mu, J_2, R, surface_mass, cD, We);

                relative_variation = keplerian_perturbed(element_id, :) - keplerian_0(element_id);
                max_variation = 100 * max(abs(relative_variation)) / keplerian_0(element_id); % calculated in percentage 
                
                stability_map(l, k) = max_variation;
            end
        end
    end
end