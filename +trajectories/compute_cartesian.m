function out = compute_cartesian(cartesian_0, time, mu)
    %{Function that provides the trajectory and ground track of a satellite 
    % given its body of reference and the initial condition. 
    % 
    % In: 
    % cartesian_0 -- initial position in cartesian coordinates (r; v)
    % time -- linspace of calculated instants
    % mu -- planetary constant
    %
    % Out : 6*length(time) matrix of positions. Each column is a position
    %}

    % Trajectory differential equation
    function cartesian_p = ode_2bp(~, cartesian, mu)
        r = cartesian(1:3);
        v = cartesian(4:6);
        cartesian_p = [v; -mu / norm(r)^3 * r];
    end
    
    % Compute trajectory
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, cartesian] = ode113(@(t, y) ode_2bp(t, y, mu), time, cartesian_0, options);
    
    out = cartesian';
end