function [alpha, delta, latitude, longitude] = compute_ground_track(cartesian, greenwich_alpha_0, time, omega)
    %{Function that provides the trajectory and ground track of a satellite 
    % given its body of reference and the initial condition. 
    % 
    % In: 
    % cartesian -- list of cartesian position in column [r; v], with every instant being a column in crescent ordrer  
    % greenwich_alpha_0 -- initial ascension of the greenwich meridian in rad
    % time -- linspace of calculated instants
    % omega -- planet rotation angular speed in rad/s
    %
    % Out : 
    % alpha -- right ascension in rad
    % delta -- declination in rad
    % latitude -- in deg
    % longitude -- in deg
    %}
    
    % Convert to right ascension and declination in rad
    r = vecnorm(cartesian(1:3, :));
    lmn = cartesian(1:3, :) ./ r;
    delta = asin(lmn(3, :));
    alpha = atan2(lmn(2, :), lmn(1, :));
    
    % Convert to latitude longitude in deg
    greenwich_alpha = omega * (time - time(1)) + greenwich_alpha_0;
    
    latitude = mod(rad2deg(delta) + 90, 180) - 90;
    longitude = mod(rad2deg(alpha - greenwich_alpha) + 180, 360) - 180;
end