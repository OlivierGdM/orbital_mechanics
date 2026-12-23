function [time_days, kep_data] = process_celestrak_csv(data, mu_E)
    % process_celestrak_csv - Function to convert a csv file downloaded from celestrak into plotable data in keplerian elements
    %
    % PROTOTYPE:
    % [time_days_leo, kep_leo] = process_celestrak_csv(data_leo, mu_E);
    %
    % INPUT:
    % data [csv file] - data file downloaded as csv format on celestrak
    % mu_E [1]        - Gravitational parameter of the Earth [L^3/T^2]
    %
    % OUTPUT:
    % time_days [1xN] - time linspace correponding to the donwloaded data in days [T] 
    % kep_data  [6xN] - data converted in keplerian elements ready to be plotted 
    %                   [sm_axis; eccentricity; inclination; raan; arg_pericentre; mean_anomally], [L; 0; deg; deg; deg; deg]
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-12-23: First version

    % Convert epoch to elapsed days from first observation
    t_dt = datetime(data.EPOCH);
    time_days = days(t_dt - t_dt(1))';
    
    % Convert Mean Motion [rev/day] to Semi-major axis a [km]
    n_rad_s = data.MEAN_MOTION' * (2 * pi) / 86400;
    a = (mu_E ./ (n_rad_s.^2)).^(1/3);
    
    % Extract remaining elements
    e    = data.ECCENTRICITY';
    inc  = data.INCLINATION';
    RAAN = data.RA_OF_ASC_NODE';
    argp = data.ARG_OF_PERICENTER';
    M    = deg2rad(data.MEAN_ANOMALY');

    % Solve kepler's equation
    E = M;
    for k = 1:10
        E = E - (E - e .* sin(E) - M) ./ (1 - e .* cos(E));
    end
    theta = 2 * atan2(sqrt(1 + e) .* sin(E / 2), sqrt(1 - e) .* cos(E / 2));

    % Unwrap theta physically using mean motion (n) and elapsed time (dt)
    dt_sec = diff(time_days) * 86400; % Time step between observations [s]
    n_avg  = 0.5 * (n_rad_s(1:end-1) + n_rad_s(2:end)); % Average angular rate [rad/s]
    
    theta_unwrapped = zeros(size(theta));
    theta_unwrapped(1) = theta(1);
    for i = 1:length(dt_sec)
        theta_pred = theta_unwrapped(i) + n_avg(i) * dt_sec(i);
        residual   = atan2(sin(theta(i+1) - theta_pred), cos(theta(i+1) - theta_pred));
        theta_unwrapped(i+1) = theta_pred + residual;
    end

    % Assemble keplerian element vectors
    kep_data = [a; e; deg2rad([inc; RAAN; argp]); theta_unwrapped];
    
    % Unwrap RAAN and argp, and wrap inclination
    for k = 4:5
        kep_data(k, :) = unwrap(kep_data(k, :));
    end
    kep_data(3, :) = atan2(sin(kep_data(3, :)), cos(kep_data(3, :)));
    
    % Convert angles back to degrees
    kep_data(3:6, :) = rad2deg(kep_data(3:6, :));
end