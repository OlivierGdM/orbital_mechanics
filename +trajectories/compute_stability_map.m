function stability_map = compute_stability_map(sm_axis_window, inclination_window, eccentricity, time, mu, J_2, R,surface_mass, cD, We, element_id)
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
                keplerian_perturbed = trajectories.compute_gauss_perturbed(keplerian_0, time, mu, J_2, R, surface_mass, cD, We);

                relative_variation = keplerian_perturbed(element_id, :) - keplerian_0(element_id);
                max_variation = 100 * max(abs(relative_variation)) / keplerian_0(element_id); % calculated in percentage 
                
                stability_map(k, l) = max_variation;
            end
        end
    end
end