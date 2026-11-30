function out = compute_cartesian_J2(cartesian_0, time, mu, J_2, R)
    %{Function that provides the trajectory and ground track of a satellite 
    % given its body of reference and the initial condition. 
    % 
    % In: 
    % cartesian_0 -- initial position in cartesian coordinates (r; v)
    % time -- linspace of calculated instants
    % mu -- planetary constant
    % J_2 -- planetary perturbation
    % R -- planetary perturbation
    %
    % Out : 6*length(time) matrix of positions. Each column is a position
    %}

    % Trajectory differential equation
    function cartesian_p = ode_2bp(~, cartesian, mu, J_2, R)
        x = cartesian(1);
        y = cartesian(2);
        z = cartesian(3);
        v = cartesian(4:6);
        r = norm(cartesian(1:3));
        
        perturbation_J_2 = 3*J_2*mu*R^2 /(2*r^5) *[x*(5*z^2/r^2 - 1); 
                                                   y*(5*z^2/r^2 - 1); 
                                                   z*(5*z^2/r^2 - 3)];

        v_p = -mu / r^3 * [x; y; z];
        
        cartesian_p = [v; v_p + perturbation_J_2];
    end
    
    % Compute trajectory
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, cartesian] = ode113(@(t, y) ode_2bp(t, y, mu, J_2, R), time, cartesian_0, options);
    
    out = cartesian';
end