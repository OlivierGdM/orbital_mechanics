function out = compute_cartesian(cartesian_0, time, mu)
    % compute_cartesian - Function that propagates the trajectory of an object in cartesian coordinates without perturbations
    %
    % PROTOTYPE:
    % cartesian_unperturbed = compute_cartesian(cartesian_0, , time, mu);
    %
    % INPUT:
    % cartesian_0 [6]  - Integer id of the studied body
    % time [1xN]       - Evenly spaced instants at which to calculate the position [T]
    % mu [1]           - Gravitational parameter of the body [L^3/T^2]
    %
    % OUTPUT:
    % cartesian [6xN] - List of cartesian coordinates of the body, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    % 
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version

    % Trajectory differential equation
    function cartesian_p = ode_cartesian(~, cartesian, mu)
        r = cartesian(1:3);
        v = cartesian(4:6);
        cartesian_p = [v; -mu / norm(r)^3 * r];
    end
    
    % Compute trajectory
    options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14);
    [~, cartesian] = ode113(@(t, y) ode_cartesian(t, y, mu), time, cartesian_0, options);
    
    out = cartesian';
end