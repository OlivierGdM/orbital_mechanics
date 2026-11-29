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
        cartesian = rot_cardinal_orbital' *[r; 0; 0];
        x = cartesian(1);
        y = cartesian(2);
        z = cartesian(3);

        % Calculate the perturbations in cartesians and rotate them in the orbital frame 
        perturbation_J_2 = 3*J_2*mu*R^2 /(2*r^5) *[x*(5*z^2/r^2 - 1); 
                                                   y*(5*z^2/r^2 - 1); 
                                                   z*(5*z^2/r^2 - 3)];

        perturbations_orbital = rot_cardinal_orbital * perturbation_J_2;

        f_r = perturbations_orbital(1);
        f_t = perturbations_orbital(2);
        f_z = perturbations_orbital(3);

        % Compute derivatives with perturbations (Gauss' equation)
        a_p = 2*h*a / (mu*(1 - e^2)) * (e*sin(pos)*f_r + (1 + e*cos(pos))*f_t) ;
        e_p = h*( sin(pos)*f_r + (cos(pos) + (e + cos(pos))/(1 + e*cos(pos)) )*f_t ) / mu;
        inc_p = cos(arg_peri + pos)*r*f_z / h;
        raan_p = sin(arg_peri + pos)*r*f_z / (h*sin(inc));
        arg_peri_p = -h/(mu*e) * ( cos(pos)*f_r - (2 + e*cos(pos))*sin(pos)*f_t / (1 + e*cos(pos)) ) - cos(inc)*sin(arg_peri + pos)*r*f_z / (h*sin(inc));
        pos_p = mu^2*(1 + e*cos(pos))^2 / h^3 - arg_peri_p - raan_p*cos(inc);

        kepler_p = [a_p; e_p; inc_p; raan_p; arg_peri_p; pos_p];
    end
    
    % Integrate the differential equation
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, keplerian] = ode113(@(t, y) ode_gauss_J2(t, y, mu, J_2, R), time, keplerian_0, options);

    out = keplerian';
end