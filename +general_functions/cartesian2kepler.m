function kepler = cartesian2kepler(cartesian, mu)
    r_vec = cartesian(1:3, :);    
    v_vec = cartesian(4:6, :);
    h_vec = cross(r_vec, v_vec);
    N_vec = cross([0; 0; 1], h_vec);
    
    r = vecnorm(r_vec);
    v = vecnorm(v_vec);
    h = vecnorm(h_vec);
    N = vecnorm(N_vec);
    
    N_vec_normal = N_vec ./ N;
    
    % Semi-major axis
    a = -mu / (v(1)^2 - 2*mu/ r(1));
    
    % eccentricity
    e_vec = cross(v_vec, h_vec)/mu - r_vec./r;
    e = vecnorm(e_vec) ;
    
    % Inclination
    inclination = acos(h_vec(3, :) ./ h);
    
    % Right ascension of ascending node
    singularity = (inclination == 0);
    cadrant = (N_vec_normal(2, :) < 0);
    raan = singularity * (2*pi*cadrant + (1 - 2*cadrant).*acos(N_vec_normal(1, :)));
    
    % Argument of pericentre
    singularity = (e == 0);
    cadrant = (e_vec(3, :) < 0);
    arg_pericentre = singularity * (2*pi*cadrant + (1 - 2*cadrant).*acos(sum(N_vec .* e_vec, 1)) / (N*e));
    
    % anomaly 
    cadrant = ((dot(v_vec, r_vec) / r) < 0);
    position = 2*pi*cadrant + (1 - 2*cadrant).*acos(sum(r_vec .* e_vec, 1) / (r*e));
    
    kepler = [a; e; inclination; raan; arg_pericentre; position];
end
