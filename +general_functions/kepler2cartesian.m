function cartesian = kepler2cartesian(kepler, mu)
    % kepler = [a; e; inclination; raan; arg_pericentre; position];
    sm_axis = kepler(1, :);
    excentricity = kepler(2, :);
    inclination = kepler(3, :);
    raan = kepler(4, :);
    arg_pericentre = kepler(5, :);
    position = kepler(6, :);

    h = nthroot(mu * sm_axis .* (1 - excentricity.^2), 2);

    % Coordinates in perifocal frame
    r_perifocal = (h.^2/mu ./ (1 + excentricity .* cos(position))) .* [cos(position); sin(position); zeros(size(position))];
    v_perifocal = (mu ./ h) .* [-sin(position); excentricity + cos(position); zeros(size(position))];

    % Functions for creating a rotation matrix
    rotx = @(t) [1 0 0; 0 cos(t) sin(t); 0 -sin(t) cos(t)];
    rotz = @(t) [cos(t) sin(t) 0; -sin(t) cos(t) 0; 0 0 1];

    % Coordinates in Earth centered inertial equatorial frame

    r_vec = zeros(size(r_perifocal));
    v_vec = zeros(size(v_perifocal));

    for k = 1:width(r_perifocal)
        rot_cartesian_perifocal = rotz(arg_pericentre(k)) * rotx(inclination(k)) * rotz(raan(k));
        r_vec(1:3, k) = rot_cartesian_perifocal' * r_perifocal(:, k);
        v_vec(1:3, k) = rot_cartesian_perifocal' * v_perifocal(:, k);
    end

    cartesian = [r_vec; v_vec];
end