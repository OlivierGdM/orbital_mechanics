function out = compute_cartesian_perturbed(cartesian_0, time, mu, J_2, R, surface_mass, cD, We)
    % compute_cartesian_perturbed - Function that propagates the trajectory of an object in cartesian coordinates with perturbations
    %
    % PROTOTYPE:
    % cartesian_perturbed = compute_cartesian_perturbed(cartesian_0, , time, mu, J_2, R, surface_mass, c_D, We);
    %
    % INPUT:
    % cartesian_0 [6]  - Integer id of the studied body
    % time [1xN]       - Evenly spaced instants at which to calculate the position [T]
    % mu [1]           - Gravitational parameter of the body [L^3/T^2]
    % J_2 [1]          - Earth's gravitational field constant 
    % R [1]            - Earth's mean radius [L]
    % surface_mass [1] - Area over mass ratio [L^2/M]
    % cD [1]           - Coefficient of drag 
    % We [1]           - Earth's rotation angular velocity [rad/s]
    %
    % OUTPUT:
    % cartesian [6xN] - List of cartesian coordinates of the body, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    % 
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version
    out = NaN(6, length(time));

    % Check if initial state is already at or below the 100 km re-entry threshold
    if norm(cartesian_0(1:3)) - R <= 100
        return;
    end

    % Exponential atmospheric density table: [height_0 (km), rho0 (kg/m^3), H (km)]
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
    function cartesian_p = ode_cartesian_perturbed(~, cartesian, mu, J_2, R, surface_mass, cD, We)
        x = cartesian(1);
        y = cartesian(2);
        z = cartesian(3);
        v = cartesian(4:6);
        r = norm(cartesian(1:3));

        % Altitude of the satellite [km]
        height = r - R;

        % Calculate the drag perturbations

        % Clamp altitude to [100, inf) during solver trial steps so derivatives stay finite
        if height <= 100
            height_0 = rho_variation_matrix(1, 1);
            rho0 = rho_variation_matrix(1, 2);
            H = rho_variation_matrix(1, 3);
            height_atm = 100;
        elseif height > 700
            height_0 = rho_variation_matrix(end, 1);
            rho0 = rho_variation_matrix(end, 2);
            H = rho_variation_matrix(end, 3);
            height_atm = height;
        else
            height_atm = height;
            for i = 1:(size(rho_variation_matrix, 1) - 1)
                if rho_variation_matrix(i, 1) <= height && height <= rho_variation_matrix(i+1, 1)
                    height_0 = rho_variation_matrix(i, 1);
                    rho0 = rho_variation_matrix(i, 2);
                    H = rho_variation_matrix(i, 3);
                    break;
                end
            end
        end

        rho = rho0 * exp(-(height_atm - height_0) / H);

        % Relative velocity between spacecraft and rotating atmosphere [km/s]
        v_rel = v - cross([0; 0; We], cartesian(1:3));

        % Perturbing accelerations [km/s^2]
        perturbation_air_drag = -0.5 * cD * surface_mass * rho * norm(v_rel) * v_rel * 1e3;

        % Calculate J_2 perturbation
        perturbation_J_2 = 3*J_2*mu*R^2 /(2*r^5) *[x*(5*z^2/r^2 - 1); 
                                                   y*(5*z^2/r^2 - 1); 
                                                   z*(5*z^2/r^2 - 3)];


        v_p = -mu / r^3 * cartesian(1:3);
        cartesian_p = [v; v_p + perturbation_J_2 + perturbation_air_drag];
    end

    % Stop integration cleanly when altitude drops to 100 km
    function [value, isterminal, direction] = reentry_event(~, cartesian, R)
        value = norm(cartesian(1:3)) - R - 100;
        isterminal = 1;
        direction = -1;
    end

    % Compute trajectory
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14, 'Events', @(t, y) reentry_event(t, y, R));
    [~, cartesian] = ode113(@(t, y) ode_cartesian_perturbed(t, y, mu, J_2, R, surface_mass, cD, We), time, cartesian_0, options);

    % Fill available steps (remaining columns stay NaN if re-entry occurred early)
    out(:, 1:size(cartesian, 1)) = cartesian';
end