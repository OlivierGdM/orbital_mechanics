function cartesian = kepler2cartesian(kepler, mu)
    % kepler2cartesian - Function to convert cartesian coordinates into keplerian elements coordinates 
    %
    % PROTOTYPE:
    % cartesian_0 = kepler2cartesian(kepler_0, mu_E);
    % certesian_list = kepler2cartesian(kepler_list, mu_E);
    %
    % INPUT:
    % kepler [6xN] - List of keplerian elements coordinates, with each column being a coordinate vector 
    %                [sm_axis; eccentricity; inclination; raan; arg_pericentre; position], [L; 0; rad; rad; rad; rad]
    % mu [1]       - Gravitational parameter of the body [L^3/T^2]
    %
    % OUTPUT:
    % cartesian [6xN] - List of cartesian coordinates of the object, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version

    % kepler = [a; e; inclination; raan; arg_pericentre; position];
    sm_axis = kepler(1, :);
    eccentricity = kepler(2, :);
    inclination = kepler(3, :);
    raan = kepler(4, :);
    arg_pericentre = kepler(5, :);
    position = kepler(6, :);

    h = nthroot(mu * sm_axis .* (1 - eccentricity.^2), 2);

    % Coordinates in perifocal frame
    r_perifocal = (h.^2/mu ./ (1 + eccentricity .* cos(position))) .* [cos(position); sin(position); zeros(size(position))];
    v_perifocal = (mu ./ h) .* [-sin(position); eccentricity + cos(position); zeros(size(position))];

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