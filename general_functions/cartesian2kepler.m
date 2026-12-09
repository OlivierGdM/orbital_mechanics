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
cos_i = max(-1, min(1, h_vec(3, :) ./ h));
inclination = acos(cos_i);

% Right ascension of ascending node (vettoriale)
tol = 1e-12;
valid_i = (N > tol);
cos_raan = max(-1, min(1, N_vec(1, :) ./ max(N, realmin)));
quad_raan = (N_vec(2, :) < 0);
raan = valid_i .* (2*pi*quad_raan + (1 - 2*quad_raan) .* acos(cos_raan));

% Argument of pericentre (vettoriale + fix parentesi)
denom_w = N .* e;
valid_w = (denom_w > tol);
cos_w = max(-1, min(1, dot(N_vec, e_vec, 1) ./ max(denom_w, realmin)));
quad_w = (e_vec(3, :) < 0);
arg_pericentre = valid_w .* (2*pi*quad_w + (1 - 2*quad_w) .* acos(cos_w));

% True anomaly (vettoriale)
valid_e = (e > tol);
cos_theta = max(-1, min(1, dot(r_vec, e_vec, 1) ./ max(r .* e, realmin)));
quad_theta = (dot(v_vec, r_vec, 1) < 0);
position = valid_e .* (2*pi*quad_theta + (1 - 2*quad_theta) .* acos(cos_theta));

kepler = [a; e; inclination; raan; arg_pericentre; position];
end
