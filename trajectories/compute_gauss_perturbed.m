function out = compute_gauss_perturbed(keplerian_0, time, mu, J_2, R, surface_mass, cD, We)
    % compute_gauss_perturbed - Function that propagates the trajectory of an object in keplerian elements using gauss' equations with perturbations
    %
    % PROTOTYPE:
    % keplerian_perturbed = compute_gauss_perturbed(keplerian_0, time, mu, J_2, R, surface_mass, c_D, We);
    %
    % INPUT:
    % kepler [6]       - List of keplerian elements coordinates, with each column being a coordinate vector 
    %                    [sm_axis; eccentricity; inclination; raan; arg_pericentre; position], [L; 0; rad; rad; rad; rad]
    % time [1xN]       - Evenly spaced instants at which to calculate the position [T]
    % mu [1]           - Gravitational parameter of the body [L^3/T^2]
    % J_2 [1]          - Earth's gravitational field constant 
    % R [1]            - Earth's mean radius [L]
    % surface_mass [1] - Area over mass ratio [L^2/M]
    % cD [1]           - Coefficient of drag 
    % We [1]           - Earth's rotation angular velocity [rad/s]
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

    % Gauss equations
    function kepler_p = ode_gauss_perturbed(~, kepler, mu, J_2, R, surface_mass, cD, We)
        a = kepler(1);
        e = kepler(2);
        inc = kepler(3); 
        raan = kepler(4); 
        arg_peri = kepler(5); 
        pos = kepler(6);

        % Convert and calculate useful values
        h = sqrt(mu*a*(1 - e^2));
        r = h^2 / (mu*(1 + e*cos(pos)));

        % Rotation matrix from cartesians to local orbital frame 
        rotx = @(t) [1 0 0; 0 cos(t) sin(t); 0 -sin(t) cos(t)];
        rotz = @(t) [cos(t) sin(t) 0; -sin(t) cos(t) 0; 0 0 1];

        rot_cardinal_orbital = rotz(arg_peri + pos) * rotx(inc) * rotz(raan);

        % Get cartesian coordinates
        cartesian = kepler2cartesian(kepler, mu);
        x = cartesian(1);
        y = cartesian(2);
        z = cartesian(3);
        v = cartesian(4:6);

        % Calculate the drag perturbation

        % Altitude of the satellite [km]
        height = r - R;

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

        perturbations_orbital = rot_cardinal_orbital * (perturbation_J_2 + perturbation_air_drag);

        f_r = perturbations_orbital(1);
        f_t = perturbations_orbital(2);
        f_z = perturbations_orbital(3);

        % Compute derivatives with perturbations (Gauss' equation)
        a_p = 2*h*a / (mu*(1 - e^2)) * (e*sin(pos)*f_r + (1 + e*cos(pos))*f_t);
        e_p = h*( sin(pos)*f_r + (cos(pos) + (e + cos(pos))/(1 + e*cos(pos)) )*f_t ) / mu;
        inc_p = cos(arg_peri + pos)*r*f_z / h;
        raan_p = sin(arg_peri + pos)*r*f_z / (h*sin(inc));
        arg_peri_p = -h/(mu*e) * ( cos(pos)*f_r - (2 + e*cos(pos))*sin(pos)*f_t / (1 + e*cos(pos)) ) - cos(inc)*sin(arg_peri + pos)*r*f_z / (h*sin(inc));
        pos_p = mu^2*(1 + e*cos(pos))^2 / h^3 - arg_peri_p - raan_p*cos(inc);

        kepler_p = [a_p; e_p; inc_p; raan_p; arg_peri_p; pos_p];
    end

    % Stop integration cleanly when altitude drops to 100 km
    function [value, isterminal, direction] = reentry_event(~, kepler, mu, R)
        cartesian = kepler2cartesian(kepler, mu);
        value = norm(cartesian(1:3)) - R - 100;
        isterminal = 1;
        direction = -1;
    end
    
    % Compute trajectory
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-14, 'Events', @(t, y) reentry_event(t, y, mu, R));
    [~, keplerian] = ode113(@(t, y) ode_gauss_perturbed(t, y, mu, J_2, R, surface_mass, cD, We), time, keplerian_0, options);

    out = keplerian';
end