function out = compute_gauss_J2(keplerian_0, time, mu, J_2, R)
    %{Function that provides the trajectory and ground track of a satellite 
    % given its body of reference and the initial condition. 
    % 
    % In: 
    % keplerian_0 -- initial position in column vector keplerian coordinates [sm_axis; eccentricity; inclination; raan; arg_pericentre; position]
    % time -- linspace of calculated instants
    % mu -- planetary constant
    % J_2 -- planetary perturbation
    % R -- planetary perturbation
    %
    % Out : List of keplerian coordinates written vertically [sm_axis; eccentricity; inclination; raan; arg_pericentre; position],
    %       with each column as an instant
    %}

    % Gauss equations
    function kepler_p = ode_gauss_J2(~, kepler, mu, J_2, R)
        a = kepler(1);
        e = kepler(2);
        inc = kepler(3); 
        % raan = kepler(4); 
        arg_peri = kepler(5); 
        pos = kepler(6);

        % Convert and calculate useful values
        cartesian = general_functions.kepler2cartesian(kepler, mu);
        z = cartesian(3);

        h = sqrt(mu*a*(1 - e^2));
        r = h^2 / (mu*(1 + e*cos(pos)));

        % J_2 perturbation /!\ Wrong formula !
        f_r = 3*mu*J_2*R^2 * (5*z^2/r^2 - 1) / (2*r^4);
        f_t = 0;
        f_z = 3*mu*J_2*R^2 * z*(5*z^2/r^2 - 3) / (2*r^5);

        % Compute derivatives (Gauss' equation)
        a_p = 2*h*a*(e*sin(pos)*f_r + (1+e*cos(pos))*f_t) / (mu*(1 - e^2));
        e_p = h*(sin(pos)*f_r + (cos(pos) + (e + cos(pos))/(1 + e*cos(pos)))*f_t) / mu;
        inc_p = cos(arg_peri + pos)*r*f_z / h;
        raan_p = sin(arg_peri + pos)*r*f_z / (h*sin(inc));
        arg_peri_p = -h*(cos(pos)*f_r - (2 + e*cos(pos))*sin(pos)*f_t / (1 + e*cos(pos))) / (mu*e) - cos(inc)*sin(arg_peri + pos)*r*f_z / (h*sin(inc));
        pos_p = mu^2*(1 + e*cos(pos))^2 / h^3 - arg_peri_p - raan_p*cos(inc);

        kepler_p = [a_p; e_p; inc_p; raan_p; arg_peri_p; pos_p];
    end
    
    % Integrate the differential equation
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, keplerian] = ode113(@(t, y) ode_gauss_J2(t, y, mu, J_2, R), time, keplerian_0, options);

    out = keplerian';
end