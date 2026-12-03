function out = compute_cartesian_perturbed(cartesian_0, time, mu, J_2, R, surface_mass, cD, We)
    %{Function that provides the trajectory and ground track of a satellite 
    % given its body of reference and the initial condition. 
    % 
    % In: 
    % cartesian_0 -- initial position in cartesian coordinates (r; v)
    % time -- linspace of calculated instants
    % mu -- planetary constant
    % J_2 -- planetary perturbation
    % R -- Radius of th earth 
    % surface_mass -- the ratio of incident surface and the mass of the s/c
    %                 for the air drag 
    % cD -- coefficient of air drag 
    %
    % Out : 6*length(time) matrix of positions. Each column is a position
    %}

    out = NaN(6, length(time));

    % Check if initial state is already at or below the 100 km re-entry threshold
    if norm(cartesian_0(1:3)) - R <= 100
        return;
    end

    % Calculate the perturbations in cartesians and rotate them in the orbital frame 

    % Exponential atmospheric density table: [h0 (km), rho0 (kg/m^3), H (km)]
    rho_variation_matrix = [
        100  5.297e-7   5.877
        110  9.661e-8   7.263
        120  2.438e-8   9.473
        130  8.484e-9  12.636
        140  3.845e-9  16.149
        150  2.070e-9  22.523
        180  5.464e-10 29.740
        200  2.789e-10 37.105
        250  7.248e-11 45.546
        300  2.418e-11 53.628
        350  9.518e-12 53.298
        400  3.725e-12 58.515
        450  1.585e-12 60.828
        500  6.967e-13 63.822
        600  1.454e-13 71.835
        700  3.614e-14 88.667
        ];

    % Trajectory differential equation (must always return finite values for odezero)
    function cartesian_p = ode_2bp(~, cartesian)
        x = cartesian(1);
        y = cartesian(2);
        z = cartesian(3);
        v = cartesian(4:6);
        r = norm(cartesian(1:3));

        % Altitude of the satellite [km]
        h = r - R;

        % Clamp altitude to [100, inf) during solver trial steps so derivatives stay finite
        if h <= 100
            h0 = rho_variation_matrix(1, 1);
            rho0 = rho_variation_matrix(1, 2);
            H = rho_variation_matrix(1, 3);
            h_atm = 100;
        elseif h > 700
            h0 = rho_variation_matrix(end, 1);
            rho0 = rho_variation_matrix(end, 2);
            H = rho_variation_matrix(end, 3);
            h_atm = h;
        else
            h_atm = h;
            for i = 1:(size(rho_variation_matrix, 1) - 1)
                if rho_variation_matrix(i, 1) <= h && h <= rho_variation_matrix(i+1, 1)
                    h0 = rho_variation_matrix(i, 1);
                    rho0 = rho_variation_matrix(i, 2);
                    H = rho_variation_matrix(i, 3);
                    break;
                end
            end
        end

        rho = rho0 * exp(-(h_atm - h0) / H);

        % Relative velocity between spacecraft and rotating atmosphere [km/s]
        v_rel = v - cross([0; 0; We], cartesian(1:3));

        % Safeguard radius against division by zero on large trial steps
        r_safe = max(r, 100);

        % Perturbing accelerations [km/s^2]
        perturbation_air_drag = -0.5 * cD * surface_mass * rho * norm(v_rel) * v_rel * 1e3;

        % Calculate J_2 perturbation
        perturbation_J_2 = 3 * J_2 * mu * R^2 / (2 * r_safe^5) * [
            x * (5 * z^2 / r_safe^2 - 1);
            y * (5 * z^2 / r_safe^2 - 1);
            z * (5 * z^2 / r_safe^2 - 3)
            ];

        v_p = -mu / r_safe^3 * [x; y; z];
        cartesian_p = [v; v_p + perturbation_J_2 + perturbation_air_drag];
    end

    % Stop integration cleanly when altitude drops to 100 km
    function [value, isterminal, direction] = reentry_event(~, cartesian)
        value = (norm(cartesian(1:3)) - R) - 100;
        isterminal = 1;
        direction = -1;
    end

    % Compute trajectory
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14, 'Events', @reentry_event);
    [~, cartesian] = ode113(@ode_2bp, time, cartesian_0, options);

    % Fill available steps (remaining columns stay NaN if re-entry occurred early)
    out(:, 1:size(cartesian, 1)) = cartesian';
end