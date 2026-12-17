%
% Created on nov 27 2026
%

clc; close all; clear; 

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

R_mars = astroConstants(24);
R_atmosphere_mars = 150;

start_date = [2030, 1, 1, 0, 0, 0];
start_date_mjd2000 = date2mjd2000(start_date);
end_date = [2060, 1, 1, 0, 0, 0];
end_date_mjd2000 = date2mjd2000(end_date);

entire_time_span = start_date_mjd2000 : 1 : end_date_mjd2000;



% -------------------------------------
% Calculate general transfer windows
% -------------------------------------

margin = 30;     % days
precision = deg2rad(20); 
large_step_size = 3;
flight_angles = deg2rad([135, 180, 225]);
tranfer_types = ["I", "H", "II"];
transfer_windows = {};

for k = 1:size(flight_angles, 2)
    for l = 1:size(flight_angles, 2)
    
        flight_angle_1 = flight_angles(k);
        flight_angle_2 = flight_angles(l);

        % Calculate transfer time from ideal flight angles
        [~, ~, transfer_asteroid_mars, transfer_mars_earth] = find_angular_window(id_asteroid, id_mars, id_earth, flight_angle_1, flight_angle_2);
        transfer_asteroid_mars = floor(transfer_asteroid_mars /3600 /24);
        transfer_mars_earth = floor(transfer_mars_earth /3600 /24);

        % Find time windows for given flight angles
        possible_departures = find_time_window(id_asteroid, id_mars, id_earth, precision, entire_time_span, flight_angle_1, flight_angle_2);

        % Group consecutive valid days to form proto-windows
        indices = find(possible_departures);
        if isempty(indices)
            continue
        end
        breaks = [0; find(diff(indices) > 5)'; numel(indices)];
        groups = arrayfun(@(j) indices(breaks(j)+1:breaks(j+1)), 1:numel(breaks)-1, 'UniformOutput', false);
        window_starts = cellfun(@(x) entire_time_span(x(1)), groups);
        window_ends = cellfun(@(x) entire_time_span(x(end)), groups);

        % Compute actual time windows from the proto-windows and save them
        for m = 1:numel(window_starts)
            departure_window      = window_starts(m) - margin ...
                                    : large_step_size ...
                                    : window_ends(m) + margin;

            gravity_assist_window = window_starts(m) + transfer_asteroid_mars - 2*margin ...
                                    : large_step_size ...
                                    : window_ends(m) + transfer_asteroid_mars + 2*margin;

            arrival_window        = window_starts(m) + transfer_asteroid_mars + transfer_mars_earth - 3*margin ...
                                    : large_step_size ...
                                    : window_ends(m) + transfer_asteroid_mars + transfer_mars_earth + 3*margin;
            
            tranfer_type = join([tranfer_types(k), tranfer_types(l)], "-");

            transfer_windows(end + 1, :) = {departure_window, gravity_assist_window, arrival_window, tranfer_type};
        end
    end
end



% -------------------------------------
% Calculate 3d porkchops and minimum delta_v on estimated windows
% -------------------------------------

transfer_costs_porkchops = cell(size(transfer_windows, 1), 1);
large_results_table = table('Size', [size(transfer_windows, 1), 7], ...
                            'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'string'}, ...
                            'VariableNames', {'Dep_MJD2000', 'GA_MJD2000', 'Arr_MJD2000', 'TOF1_days', 'TOF2_days', 'DeltaV_min', 'Transfer'});

parfor k = 1:size(transfer_windows, 1)
    departure_window      = transfer_windows{k, 1};
    gravity_assist_window = transfer_windows{k, 2};
    arrival_window        = transfer_windows{k, 3};

    transfer_costs_porkchops{k} = compute_3d_porkchop_optimised(departure_window, gravity_assist_window, arrival_window, id_asteroid, id_mars, id_earth, mu_mars, R_mars+R_atmosphere_mars);

    % Calculate minimum delta V
    [deltaV_min, idx] = min(transfer_costs_porkchops{k}(:), [], 'omitnan');
    [dep_opt, ga_opt, arr_opt] = ind2sub(size(transfer_costs_porkchops{k}), idx);

    if isnan(deltaV_min)
        large_results_table(k, :) = {NaN, NaN, NaN, NaN, NaN, NaN, transfer_windows{k, 4}};
    else
        t_dep = departure_window(dep_opt);
        t_ga  = gravity_assist_window(ga_opt);
        t_arr = arrival_window(arr_opt);
        large_results_table(k, :) = {t_dep, t_ga, t_arr, t_ga - t_dep, t_arr - t_ga, deltaV_min, transfer_windows{k, 4}};
    end
end



% -------------------------------------
% Refine the search for the most promising days
% -------------------------------------

delta_v_ceil = 15;
promising_results_mask = large_results_table{:, 6} < delta_v_ceil;
promising_table = large_results_table(promising_results_mask, :);
fine_step_size = 1/12;
n_candidates = size(promising_table, 1);

if n_candidates > 0
    fine_transfer_costs_porkchops = cell(n_candidates, 1);
    fine_results_table = table('Size', [n_candidates, 7], ...
                            'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'string'}, ...
                            'VariableNames', {'Dep_MJD2000', 'GA_MJD2000', 'Arr_MJD2000', 'TOF1_days', 'TOF2_days', 'DeltaV_min', 'Transfer'});

    parfor k = 1:n_candidates
        promising_departure =      promising_table{k, 1};
        promising_gravity_assist = promising_table{k, 2};
        promising_arrival =        promising_table{k, 3};

        departure_window      = promising_departure - 2*large_step_size ...
                            : fine_step_size ...
                            : promising_departure + 2*large_step_size;

        gravity_assist_window = promising_gravity_assist - 2*large_step_size ...
                            : fine_step_size ...
                            : promising_gravity_assist + 2*large_step_size;

        arrival_window        = promising_arrival - 3*large_step_size ...
                            : fine_step_size ...
                            : promising_arrival + 3*large_step_size;

        fine_transfer_costs_porkchops{k} = compute_3d_porkchop_optimised(departure_window, gravity_assist_window, arrival_window, id_asteroid, id_mars, id_earth, mu_mars, R_mars+R_atmosphere_mars);

        % Calculate minimum delta V
        [deltaV_min, idx] = min(fine_transfer_costs_porkchops{k}(:), [], 'omitnan');
        [dep_opt, ga_opt, arr_opt] = ind2sub(size(fine_transfer_costs_porkchops{k}), idx);

        if isnan(deltaV_min)
            fine_results_table(k, :) = {NaN, NaN, NaN, NaN, NaN, NaN, promising_table{k, 7}};
        else
            t_dep = departure_window(dep_opt);
            t_ga  = gravity_assist_window(ga_opt);
            t_arr = arrival_window(arr_opt);
            fine_results_table(k, :) = {t_dep, t_ga, t_arr, t_ga - t_dep, t_arr - t_ga, deltaV_min, promising_table{k, 7}};
        end
    end
end



% -------------------------------------
% Display results
% -------------------------------------

fprintf('Calculations on estimated windows:\n');
disp(large_results_table);

fprintf('\nRefined results on promising windows:\n');
disp(fine_results_table);