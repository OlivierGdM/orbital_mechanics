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
flight_angles = [deg2rad(125), deg2rad(140), pi, deg2rad(270)];
tranfer_types = ["I", "Ibis" "H", "II"];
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
        breaks = [0; find(diff(indices) > 1)'; numel(indices)];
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
% refine the search for the most promising days
% -------------------------------------

delta_v_ceil = 15;
promising_results_mask = large_results_table{:, 6} < delta_v_ceil;
promising_table = large_results_table(promising_results_mask, :);
fine_step_size = 1;
n_candidates = size(promising_table, 1);
% [promising_delta_v , promising_idx] = mink(large_results_table{:, 6}, 3);

if n_candidates > 0
    fine_transfer_costs_porkchops = cell(n_candidates, 1);
    fine_results_table = table('Size', [n_candidates, 7], ...
                            'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'string'}, ...
                            'VariableNames', {'Dep_MJD2000', 'GA_MJD2000', 'Arr_MJD2000', 'TOF1_days', 'TOF2_days', 'DeltaV_min', 'Transfer'});

    parfor k = 1:n_candidates
        % if isnan(promising_delta_v(k))
        %     continue;
        % end

        promising_departure =      promising_table{k, 1};
        promising_gravity_assist = promising_table{k, 2};
        promising_arrival =        promising_table{k, 3};

        departure_window      = promising_departure - 2*large_step_size ...
                            : fine_step_size ...
                            : promising_departure + 2*large_step_size;

        gravity_assist_window = promising_gravity_assist - 3*large_step_size ...
                            : fine_step_size ...
                            : promising_gravity_assist + 3*large_step_size;

        arrival_window        = promising_arrival - 4*large_step_size ...
                            : fine_step_size ...
                            : promising_arrival + 4*large_step_size;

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
% Refine the search for the most promising day with fmincon
% -------------------------------------

if size(fine_results_table, 1) > 0
    [deltaV_global_min, best_win] = min(fine_results_table{:, 6}, [], 'omitnan');

    if ~isnan(deltaV_global_min)
        x0 = [fine_results_table{best_win, 1}, ...
              fine_results_table{best_win, 2}, ...
              fine_results_table{best_win, 3}];

        best_dates_calendar = [mjd20002date(x0(1));
                               mjd20002date(x0(2));
                               mjd20002date(x0(3))];

        lb = x0 - 30;
        ub = x0 + 30;
        options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter', 'FiniteDifferenceStepSize', 1e-6);

        [x_opt, dv_opt] = fmincon(@(x) costFun(x, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU), ...
            x0, [], [], [], [], lb, ub, [], options);

        date_dep_opt  = mjd20002date(x_opt(1))
        date_arr1_opt = mjd20002date(x_opt(2))
        date_arr2_opt = mjd20002date(x_opt(3))
        TOF_opt1 = x_opt(2) - x_opt(1) % [jours]
        TOF_opt2 = x_opt(3) - x_opt(2) % [jours]
        dv_opt                         % [km/s]
    end
end

function dv = costFun(x, id_asteroid, id_mars, id_earth, mu_sun,mu_mars, AU)

    [kep_dep,~, ~] = ephAsteroids( x(1), id_asteroid );
    
    cartesian_dep = kepler2cartesian(kep_dep', mu_sun);
    r_dep_asteroid = cartesian_dep(1:3);
    v_dep_asteroid = cartesian_dep(4:6);
    
    [kep_arr, muSun] = uplanet(x(2), id_mars);
    
    cartesian_arr = kepler2cartesian(kep_arr', muSun);
    r_arr_mars = cartesian_arr(1:3);
    v_arr_mars = cartesian_arr(4:6);
    
    
    TOF = (x(2) - x(1))*24*3600;
    if TOF<=0
        dv = 1e3;
        return;
    end
    
    [~,P,E,ERROR,VI_trans1,VF_trans1] = lambertMR(r_dep_asteroid, r_arr_mars, TOF, muSun, 0,0,0,0);
    if ERROR ~= 0
        dv = 1e3; 
        return;
    end
    
    rp_trans1 = norm(P/(1+E));
    if rp_trans1 < 0.2*AU
        dv = 1e3;
        return;
    end
    
    deltaV_dep_trans1 = norm(VI_trans1(:) - v_dep_asteroid(:));
    
    [kep_arr, muSun] = uplanet(x(3), id_earth);
    
    cartesian_arr = kepler2cartesian(kep_arr', muSun);
    r_arr_earth = cartesian_arr(1:3);
    v_arr_earth = cartesian_arr(4:6);
    
    
    TOF2 = (x(3) - x(2))*24*3600;
    if TOF2 <= 0
        dv = 1e3;
        return;
    end
    
    [~,P_trans2,E_trans2,ERROR2,VI_trans2,VF_trans2] = lambertMR(r_arr_mars, r_arr_earth, TOF2, muSun, 0,0,0,0);
    if ERROR2 ~= 0
        dv = 1e3; 
        return;
    end
    
    rp_trans2 = norm(P_trans2/(1+E_trans2));
    if rp_trans2 < 0.2*AU
        dv = 1e3;
        return;
    end
    
    deltaV_arr_trans2 = norm(v_arr_earth(:) - VF_trans2(:));
    
    v_min_vec = VF_trans1(:) - v_arr_mars(:);
    v_sup_vec = VI_trans2(:) - v_arr_mars(:);
    v_min = norm(v_min_vec);
    v_sup = norm(v_sup_vec);
    
    delta_hyp_GPA  = acos(dot(v_min_vec, v_sup_vec) / (norm(v_sup_vec)*norm(v_min_vec)));
    
    
    r_min = astroConstants(24) + 150; 
    
    
    delta_fun = @(rp) asin(1 / (1 + rp * v_min^2 / mu_mars)) + ...
        asin(1 / (1 + rp * v_sup^2 / mu_mars)) - delta_hyp_GPA;
    
    
    if delta_fun(r_min) <= 0 
        dv = 1e3;
        return;
    end
    
    rp = fzero(delta_fun, [r_min, 1e9]);
    
    v_pericenter_min = sqrt(mu_mars * (2/rp + v_min^2 / mu_mars));
    v_pericenter_sup = sqrt(mu_mars * (2/rp + v_sup^2 / mu_mars));
    delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);
    
    dv = delta_v_pericenter + deltaV_dep_trans1 + deltaV_arr_trans2 ;

end



% -------------------------------------
% Plot the results
% -------------------------------------

% To do :
% - Move plots form previous section
% - Refine window plotter
% - Plot transfer trajectories with the windows too

% for k = 1:size(window_starts, 2)
% % Plot the asteroid and planet position at times of manœvre
%     figure()
%     [cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, departure_window(1));
%     [cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, arrival_window(1));
%     [cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, gravity_assist_window(1));
%     [cartesian_asteroid_0, ~] = compute_asteroid_cartesian(id_asteroid, departure_window(end));
%     [cartesian_earth_0, ~] = compute_planet_cartesian(id_earth, arrival_window(end));
%     [cartesian_mars_0, ~] = compute_planet_cartesian(id_mars, gravity_assist_window(end));
    
%     % Plot the windows
%     plot_orbit(cartesian_asteriod,time_asteroid, plot_sun=true)
%     plot_orbit(cartesian_earth, time_earth)
%     plot_orbit(cartesian_mars, time_mars)
%     plot_orbit(cartesian_asteroid_0, time_asteroid)
%     plot_orbit(cartesian_earth_0, time_earth)
%     plot_orbit(cartesian_mars_0, time_mars)
%     hold off

%     % Plot the trajectories
%     [cartesian_asteriod_trans, time_asteroid] = compute_asteroid_cartesian(id_asteroid, departure_window(dep_opt));
%     [cartesian_mars_trans, time_mars] = compute_planet_cartesian(id_mars, gravity_assist_window(ga_opt));
%     [cartesian_earth_trans, time_earth] = compute_planet_cartesian(id_earth, arrival_window(arr_opt));


%     TOF_trans1 = (gravity_assist_window(ga_opt) - departure_window(dep_opt))*24*3600;
%     [~,~,~,~,VI_trans1,VF_trans1,TPAR_trans1,THETA_trans1] = lambertMR(cartesian_asteriod_trans(1:3,1),cartesian_mars_trans(1:3,1),TOF_trans1,mu_sun,0,0,0,0);

%     position0 = [cartesian_asteriod_trans(1:3,1);VI_trans1'];
%     kepler_trans1 = cartesian2kepler(position0, mu_sun);
%     theta_start = kepler_trans1(6);
%     cartesian_trans1 = [];
%     for l = theta_start:0.01: (theta_start + THETA_trans1)
%         kepler_trans1(6) = l;
%         cartesian_trans1(:, end+1) = kepler2cartesian(kepler_trans1, mu_sun);
%     end

%     time_trans1 = linspace( departure_window(dep_opt), gravity_assist_window(ga_opt), size(cartesian_trans1, 2));

%     TOF_trans2 = (arrival_window(arr_opt) - gravity_assist_window(ga_opt))*24*3600;
%     [~,~,~,~,VI_trans2,VF_trans2,TPAR_trans2,THETA_trans2] = lambertMR(cartesian_mars_trans(1:3,1),cartesian_earth_trans(1:3,1),TOF_trans2,mu_sun,0,0,0,0);

%     position0_trans2 = [cartesian_mars_trans(1:3,1);VI_trans2'];
%     kepler_trans2 = cartesian2kepler(position0_trans2, mu_sun);
%     theta_start_trans2 = kepler_trans2(6);
%     cartesian_trans2 = [];
%     for l = theta_start_trans2:0.01: (theta_start_trans2 + THETA_trans2)
%         kepler_trans2(6) = l;
%         cartesian_trans2(:, end+1) = kepler2cartesian(kepler_trans2, mu_sun);
%     end

%     time_trans2 = linspace( gravity_assist_window(ga_opt), arrival_window(arr_opt), size(cartesian_trans2, 2));

%     figure()
%     plot_orbit(cartesian_asteriod_trans,time_asteroid, plot_sun=true)
%     plot_orbit(cartesian_earth_trans, time_earth)
%     plot_orbit(cartesian_mars_trans, time_mars)
%     plot_orbit(cartesian_trans1, time_trans1)
%     plot_orbit(cartesian_trans2, time_trans2)
%     hold off
% end
