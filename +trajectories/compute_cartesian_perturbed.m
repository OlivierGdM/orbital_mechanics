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

    % Trajectory differential equation
    function cartesian_p = ode_2bp(~, cartesian, mu, J_2, R, surface_mass, cD, We)
        x = cartesian(1);
        y = cartesian(2);
        z = cartesian(3);
        v = cartesian(4:6);
        r = norm(cartesian(1:3));

        % altitude of the satellite 
        h = r - R; 

        % initial conditions for different altitude of the exponential
        % model of the density variation 

        rho_variation_matrix = [100  5.297e-7   5.877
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
            700  3.614e-14 88.667 ];

        for i = 1:15 % numbers of rows
            if rho_variation_matrix(i, 1)<= h && rho_variation_matrix(i+1, 1)>= h
                h0 = rho_variation_matrix(i, 1);
                rho0 = rho_variation_matrix(i, 2);
                H = rho_variation_matrix(i, 3);
            elseif h > 700
                h0 = rho_variation_matrix(end, 1);
                rho0 = rho_variation_matrix(end, 2);
                H = rho_variation_matrix(end, 3);
            end
        end 

        % In the cicle we don't have evaluated the values for altitudes
        % lower than 100 km, this is because in this case we are in the
        % atmosphere of the Earth and the satellite is in a return phase.

        rho = rho0*exp(-(h-h0)/H);

        % relative velocity between the s/c and the Earth rotation 
        v_rel = v - cross([0 0 We]', cartesian(1:3));

        perturbation_air_drag = -0.5* cD * (surface_mass) * rho * norm(v_rel)*v_rel *1e3; % acceleration 
        
        perturbation_J_2 = 3*J_2*mu*R^2 /(2*r^5) *[x*(5*z^2/r^2 - 1); 
                                                   y*(5*z^2/r^2 - 1); 
                                                   z*(5*z^2/r^2 - 3)];

        v_p = -mu / r^3 * [x; y; z];
        
        cartesian_p = [v; v_p + perturbation_J_2 + perturbation_air_drag];
    end
    
    % Compute trajectory
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, cartesian] = ode113(@(t, y) ode_2bp(t, y, mu, J_2, R, surface_mass, cD, We), time, cartesian_0, options);
    
    out = cartesian';
end