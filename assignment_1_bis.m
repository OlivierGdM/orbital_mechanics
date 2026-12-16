%
% Created on nov 27 2026
%

% clc; close all; clear; 

addpath("./general_functions");
addpath("./om_functions");
addpath("./trajectories");
addpath("./time_conversion");

% -------------------------------------
% Simulation parameters
% -------------------------------------
periods = 1;
iterations_per_period = 10000;

id_asteroid = 549083;
id_earth = 3;
id_mars = 4;


mu_sun = astroConstants(4); % gravitational constant of the sun 
mu_mars = astroConstants(14);
AU = astroConstants(2);

start_date = [2030, 1, 1, 0, 0, 0];
start_date_mjd2000 = date2mjd2000(start_date);
end_date = [2060, 1, 1, 0, 0, 0];
end_date_mjd2000 = date2mjd2000(end_date);

entire_time_span = start_date_mjd2000 : 1 : end_date_mjd2000;

% -------------------------------------
% Visualize the initial trajectories of the bodies
% -------------------------------------

% To do : can be removed eventually

[cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, start_date_mjd2000);
[cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, start_date_mjd2000);
[cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, start_date_mjd2000);

% % transform the cartesian element to keplerian element 

% kepler_asteroid = cartesian2kepler(cartesian_asteriod, mu_sun);
% kepler_earth = cartesian2kepler(cartesian_earth, mu_sun);
% kepler_mars = cartesian2kepler(cartesian_mars, mu_sun);

% period_asteroid = 2*pi*sqrt( kepler_asteroid(1)^3/mu_sun ); % Orbital period [s]
% period_earth = 2*pi*sqrt( kepler_earth(1)^3/mu_sun ); % Orbital period [s]
% period_mars = 2*pi*sqrt( kepler_mars(1)^3/mu_sun ); % Orbital period [s]


plot_orbit(cartesian_asteriod,time_asteroid, plot_sun=true)
hold on
plot_orbit(cartesian_earth, time_earth)
hold on
plot_orbit(cartesian_mars, time_mars)
hold off


% last_date_asteroid = mjd20002date(start_date_mjd2000 + period_asteroid/(24*60*60));
% last_date_mars = mjd20002date(start_date_mjd2000 + period_mars/(24*60*60));
% last_date_earth = mjd20002date(start_date_mjd2000 + period_mars/(24*60*60) + period_earth/(24*60*60));



% -------------------------------------
% Calculate transfer windows
% -------------------------------------

margin = 30;     % days
precision = deg2rad(20); 
flight_angles = [deg2rad(135), pi, deg2rad(270)];
tranfer_types = ["I", "H", "II"];
transfer_windows = {};

for k = 1:size(flight_angles, 2)
    for l = 1:size(flight_angles, 2)
    
        flight_angle_1 = flight_angles(k);
        flight_angle_2 = flight_angles(l);

        % Calculate transfer time from ideal flight angles
        [~, transfer_asteroid_mars, transfer_mars_earth] = find_angular_window(id_asteroid, id_mars, id_earth, flight_angle_1, flight_angle_2);
        transfer_asteroid_mars = floor(transfer_asteroid_mars /3600 /24);
        transfer_mars_earth = floor(transfer_mars_earth /3600 /24);

        % Find time windows for given flight angles
        possible_departures = find_time_window(id_asteroid, id_mars, id_earth, precision, entire_time_span, flight_angle_1, flight_angle_2);

        % Group consecutive valid days to form proto-windows
        indices = find(possible_departures);
        breaks = [0; find(diff(indices) > 1)'; numel(indices)];
        groups = arrayfun(@(j) indices(breaks(j)+1:breaks(j+1)), 1:numel(breaks)-1, 'UniformOutput', false);
        window_starts = cellfun(@(x) entire_time_span(x(1)), groups);
        window_ends = cellfun(@(x) entire_time_span(x(end)), groups);

        % Compute actual time windows from the proto-windows and save them
        for m = 1:numel(window_starts)
            departure_window      = window_starts(m) - margin ...
                                    : 1 ...
                                    : window_ends(m) + margin;

            gravity_assist_window = window_starts(m) + transfer_asteroid_mars - 2*margin ...
                                    : 1 ...
                                    : window_ends(m) + transfer_asteroid_mars + 2*margin;

            arrival_window        = window_starts(m) + transfer_asteroid_mars + transfer_mars_earth - 3*margin ...
                                    : 1 ...
                                    : window_ends(m) + transfer_asteroid_mars + transfer_mars_earth + 3*margin;
            
            tranfer_type = join([tranfer_types(k), tranfer_types(l)], "-");

            transfer_windows(end + 1, :) = {departure_window, gravity_assist_window, arrival_window, tranfer_type};
        end
    end
end



% -------------------------------------
% Calculate 3d porkchops and minimum delta_v on estimated windows
% -------------------------------------

% To do : 
% - remove plots
% - save windows 


transfer_costs_porkchops = cell(size(transfer_windows, 1), 1);
results_table = table('Size', [size(transfer_windows, 1), 7], ...
                      'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'string'}, ...
                      'VariableNames', {'Dep_MJD2000', 'GA_MJD2000', 'Arr_MJD2000', 'TOF1_days', 'TOF2_days', 'DeltaV_min', 'Type'});

parfor k = 1:size(transfer_windows, 1)

    departure_window      = transfer_windows{k, 1};
    gravity_assist_window = transfer_windows{k, 2};
    arrival_window        = transfer_windows{k, 3};

    % % Plot the asteroid and planet position at times of manœvre
    % figure()
    % [cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, departure_window(1));
    % [cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, arrival_window(1));
    % [cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, gravity_assist_window(1));
    % [cartesian_asteroid_0, ~] = compute_asteroid_cartesian(id_asteroid, departure_window(end));
    % [cartesian_earth_0, ~] = compute_planet_cartesian(id_earth, arrival_window(end));
    % [cartesian_mars_0, ~] = compute_planet_cartesian(id_mars, gravity_assist_window(end));
    
    % % Plot the windows
    % plot_orbit(cartesian_asteriod,time_asteroid, plot_sun=true)
    % plot_orbit(cartesian_earth, time_earth)
    % plot_orbit(cartesian_mars, time_mars)
    % plot_orbit(cartesian_asteroid_0, time_asteroid)
    % plot_orbit(cartesian_earth_0, time_earth)
    % plot_orbit(cartesian_mars_0, time_mars)
    % hold off

    transfer_costs_porkchops{k} = compute_3d_porkchop(departure_window, gravity_assist_window, arrival_window, id_asteroid, id_mars, id_earth);

    % Calculate minimum delta V
    [deltaV_min, idx] = min(transfer_costs_porkchops{k}(:), [], 'omitnan');
    [dep_opt, ga_opt, arr_opt] = ind2sub(size(transfer_costs_porkchops{k}), idx);

    if isnan(deltaV_min)
        results_table(k, :) = {NaN, NaN, NaN, NaN, NaN, NaN, transfer_windows{k, 4}};
    else
        t_dep = departure_window(dep_opt);
        t_ga  = gravity_assist_window(ga_opt);
        t_arr = arrival_window(arr_opt);
        results_table(k, :) = {t_dep, t_ga, t_arr, t_ga - t_dep, t_arr - t_ga, deltaV_min, transfer_windows{k, 4}};
    end

    % % Plot the trajectories
    % [cartesian_asteriod_trans, time_asteroid] = compute_asteroid_cartesian(id_asteroid, departure_window(dep_opt));
    % [cartesian_mars_trans, time_mars] = compute_planet_cartesian(id_mars, gravity_assist_window(ga_opt));
    % [cartesian_earth_trans, time_earth] = compute_planet_cartesian(id_earth, arrival_window(arr_opt));


    % TOF_trans1 = (gravity_assist_window(ga_opt) - departure_window(dep_opt))*24*3600;
    % [~,~,~,~,VI_trans1,VF_trans1,TPAR_trans1,THETA_trans1] = lambertMR(cartesian_asteriod_trans(1:3,1),cartesian_mars_trans(1:3,1),TOF_trans1,mu_sun,0,0,0,0);

    % position0 = [cartesian_asteriod_trans(1:3,1);VI_trans1'];
    % kepler_trans1 = cartesian2kepler(position0, mu_sun);
    % theta_start = kepler_trans1(6);
    % cartesian_trans1 = [];
    % for l = theta_start:0.01: (theta_start + THETA_trans1)
    %     kepler_trans1(6) = l;
    %     cartesian_trans1(:, end+1) = kepler2cartesian(kepler_trans1, mu_sun);
    % end

    % time_trans1 = linspace( departure_window(dep_opt), gravity_assist_window(ga_opt), size(cartesian_trans1, 2));

    % TOF_trans2 = (arrival_window(arr_opt) - gravity_assist_window(ga_opt))*24*3600;
    % [~,~,~,~,VI_trans2,VF_trans2,TPAR_trans2,THETA_trans2] = lambertMR(cartesian_mars_trans(1:3,1),cartesian_earth_trans(1:3,1),TOF_trans2,mu_sun,0,0,0,0);

    % position0_trans2 = [cartesian_mars_trans(1:3,1);VI_trans2'];
    % kepler_trans2 = cartesian2kepler(position0_trans2, mu_sun);
    % theta_start_trans2 = kepler_trans2(6);
    % cartesian_trans2 = [];
    % for l = theta_start_trans2:0.01: (theta_start_trans2 + THETA_trans2)
    %     kepler_trans2(6) = l;
    %     cartesian_trans2(:, end+1) = kepler2cartesian(kepler_trans2, mu_sun);
    % end

    % time_trans2 = linspace( gravity_assist_window(ga_opt), arrival_window(arr_opt), size(cartesian_trans2, 2));

    % figure()
    % plot_orbit(cartesian_asteriod_trans,time_asteroid, plot_sun=true)
    % plot_orbit(cartesian_earth_trans, time_earth)
    % plot_orbit(cartesian_mars_trans, time_mars)
    % plot_orbit(cartesian_trans1, time_trans1)
    % plot_orbit(cartesian_trans2, time_trans2)
    % hold off
end


% -------------------------------------
% Plot the results
% -------------------------------------

% To do :
% - Move plots form previous section
% - Refine window plotter
% - Plot transfer trajectories with the windows too

% for k = 1:size(window_starts, 2)

% end
