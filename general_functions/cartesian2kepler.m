function kepler = cartesian2kepler(cartesian, mu)
    % cartesian2kepler - Function to convert cartesian state vectors into keplerian elements
    %
    % INPUT:
    % cartesian [6xN] - State vectors [rx; ry; rz; vx; vy; vz] [L, L/T]
    % mu [1]          - Gravitational parameter [L^3/T^2]
    %
    % OUTPUT:
    % kepler [6xN]    - Keplerian elements [a; e; i; raan; arg_pericentre; position] [L; -; rad; rad; rad; rad]

    N_cols = size(cartesian, 2);
    tol = 1e-10;

    r_vec = cartesian(1:3, :);    
    v_vec = cartesian(4:6, :);
    h_vec = cross(r_vec, v_vec, 1);

    z_hat = [zeros(2, N_cols); ones(1, N_cols)];
    N_vec = cross(z_hat, h_vec, 1);

    r = vecnorm(r_vec, 2, 1);
    v = vecnorm(v_vec, 2, 1);
    h = vecnorm(h_vec, 2, 1);
    N = vecnorm(N_vec, 2, 1);

    % Semi-major axis
    a = -mu ./ (v.^2 - 2*mu ./ r);

    % Eccentricity
    e_vec = cross(v_vec, h_vec, 1) / mu - r_vec ./ r;
    e = vecnorm(e_vec, 2, 1);

    % Inclination
    inclination = atan2(vecnorm(h_vec(1:2, :), 2, 1), h_vec(3, :));

    % Right ascension of ascending node
    raan = mod(atan2(N_vec(2, :), N_vec(1, :)), 2*pi);
    raan(N <= tol) = 0;

    % Argument of pericentre
    sin_w = dot(cross(N_vec, e_vec, 1), h_vec ./ h, 1);
    cos_w = dot(N_vec, e_vec, 1);
    arg_pericentre = mod(atan2(sin_w, cos_w), 2*pi);
    arg_pericentre(N <= tol | e <= tol) = 0;

    % True anomaly
    sin_theta = dot(cross(e_vec, r_vec, 1), h_vec ./ h, 1);
    cos_theta = dot(e_vec, r_vec, 1);
    position = mod(atan2(sin_theta, cos_theta), 2*pi);

    % Circular orbit case 
    circ = (e <= tol);
    if any(circ)
        sin_u = dot(cross(N_vec(:, circ), r_vec(:, circ), 1), h_vec(:, circ) ./ h(circ), 1);
        cos_u = dot(N_vec(:, circ), r_vec(:, circ), 1);
        position(circ) = mod(atan2(sin_u, cos_u), 2*pi);
    end

    % Keep NaN when they exist
    nan_mask = any(isnan(cartesian), 1);
    kepler = [a; e; inclination; raan; arg_pericentre; position];
    kepler(:, nan_mask) = NaN;
end
