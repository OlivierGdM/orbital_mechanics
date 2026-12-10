function stability_maps = compute_stability_map(sm_axis_window, inclination_window, eccentricity, time, mu, J_2, R,surface_mass, cD, We)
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
    %
    % OUTPUT:
    % stability_map [NxNx6]     - Array of maximum deviation in % from the initial value of keplerian elements, for initial conditions given in sm_axis_window
    %                             and inclination_window, with corresponding indexes for dimensions 1 and 2, and dimension 3 corresponding to the keplerian 
    %                             element index [%]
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
    end

    size_inclination = size(inclination_window, 2);
    size_sm_axis = size(sm_axis_window, 2);
    
    stability_maps = nan([size_inclination, size_sm_axis, 6]);

    parfor k = 1:size_sm_axis % Abscissa

        % Propagate the trajectories only for valid orbits
        periapsis = sm_axis_window(k) * (1 - eccentricity);
        if R < periapsis % Orbit that doesn't crash into the ground

            for l = 1:size_inclination % Ordinate
                % kepler = [sm_axis; eccentricity; inclination; raan; arg_pericentre; position];
                keplerian_0 = [sm_axis_window(k); eccentricity; inclination_window(l); 0; 0; 0];
                keplerian_perturbed = compute_gauss_perturbed(keplerian_0, time, mu, J_2, R, surface_mass, cD, We);

                for element_id = 1:6
                    relative_variation = keplerian_perturbed(element_id, :) - keplerian_0(element_id);
                    max_variation = 100 * max(abs(relative_variation)) / keplerian_0(element_id); % calculated in percentage 
                    
                    stability_maps(l, k, element_id) = max_variation;
                end
            end
        end
    end
end