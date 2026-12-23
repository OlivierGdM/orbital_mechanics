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
    M    = data.MEAN_ANOMALY';
    
    % Assemble [6 x N] matrix (in radians for angles before unwrapping)
    kep_data = [a; e; deg2rad([inc; RAAN; argp; M])];
    
    % Unwrap angular values (RAAN, argp, M) and wrap inclination
    for k = 4:6
        kep_data(k, :) = unwrap(kep_data(k, :));
    end
    kep_data(3, :) = atan2(sin(kep_data(3, :)), cos(kep_data(3, :)));
    
    % Convert angles back to degrees
    kep_data(3:6, :) = rad2deg(kep_data(3:6, :));
end