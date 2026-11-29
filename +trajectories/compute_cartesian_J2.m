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
    function Y_p = ode_2bp(~, Y, mu, J_2, R)
        r = Y(1:3);
        v = Y(4:6);
        rnorm = norm(r);
        
        aJ_2 = [r(1)*(5*r(3)^2/rnorm^2 - 1);
                r(2)*(5*r(3)^2/rnorm^2 - 1);
                r(3)*(5*r(3)^2/rnorm^2 - 3)];
    
        aJ_2 = 3/2 * J_2 * mu * R^2 /rnorm^5 * aJ_2;
        
        Y_p = [v; -mu / rnorm^3 * r + aJ_2];
    end
    
    % Compute trajectory
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, cartesian] = ode113(@(t, y) ode_2bp(t, y, mu, J_2, R), time, cartesian_0, options);
    
    out = cartesian';
end