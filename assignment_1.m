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

% -------------------------------------
% Visualize the initial trajectories of the bodies
% -------------------------------------
start_date = [2030, 1, 1, 0, 0, 0];
start_date_mjd2000 = date2mjd2000(start_date);
last_date = [2060, 1, 1, 0, 0, 0];

[cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, mjd2000=start_date_mjd2000);
[cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, mjd2000=start_date_mjd2000);
[cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, mjd2000=start_date_mjd2000);

% transform the cartesian element to keplerian element 

kepler_asteroid = cartesian2kepler(cartesian_asteriod, mu_sun);
kepler_earth = cartesian2kepler(cartesian_earth, mu_sun);
kepler_mars = cartesian2kepler(cartesian_mars, mu_sun);

period_asteroid = 2*pi*sqrt( kepler_asteroid(1)^3/mu_sun ); % Orbital period [s]
period_earth = 2*pi*sqrt( kepler_earth(1)^3/mu_sun ); % Orbital period [s]
period_mars = 2*pi*sqrt( kepler_mars(1)^3/mu_sun ); % Orbital period [s]


plot_orbit(cartesian_asteriod,time_asteroid, plot_sun=true)
hold on
plot_orbit(cartesian_earth, time_earth)
hold on
plot_orbit(cartesian_mars, time_mars)
hold off


last_date_asteroid = mjd20002date(start_date_mjd2000 + period_asteroid/(24*60*60));
last_date_mars = mjd20002date(start_date_mjd2000 + period_mars/(24*60*60));
last_date_earth = mjd20002date(start_date_mjd2000 + period_mars/(24*60*60) + period_earth/(24*60*60));

%% evaluation of homann transfer 

rp_asteroid = kepler_asteroid(1) * (1 - kepler_asteroid(2));
ra_asteroid = kepler_asteroid(1) * (1 + kepler_asteroid(2));

rp_mars = kepler_mars(1) * (1 - kepler_mars(2));
ra_mars = kepler_mars(1) * (1 + kepler_mars(2));

rp_earth = kepler_earth(1) * (1 - kepler_earth(2));
ra_earth = kepler_earth(1) * (1 + kepler_earth(2));

a_trans1_homann = (rp_asteroid + ra_mars) / 2;
period_trans1_homann = pi*sqrt( a_trans1_homann^3/mu_sun ) ;
a_trans2_homann = (ra_mars + rp_earth) / 2;
period_trans2_homann = pi*sqrt( a_trans2_homann^3/mu_sun ) ;

%% -------------------------------------
% Initial evaluation of deltaVs in order to find a window 
% -------------------------------------

% Our aim in this part is to evaluate the first delta_V, which is the
% delta_V of the departure date. 

mjd2000_departure_trans1 = date2mjd2000(start_date) : 30 : date2mjd2000(last_date);
mjd2000_arrive_trans1   = date2mjd2000(start_date) : 30 : date2mjd2000(last_date);
mjd2000_arrive_trans2    = date2mjd2000(start_date) : 30 : date2mjd2000(last_date);
dim_departures_trans1 = numel(mjd2000_departure_trans1);
dim_arrive_trans1    = numel(mjd2000_arrive_trans1);
dim_arrive_trans2     = numel(mjd2000_arrive_trans2);

deltaV_tot = NaN(dim_departures_trans1, dim_arrive_trans1, dim_arrive_trans2);

% Pre-calcolo stati cartesiani su tutta la griglia iniziale (366 istanti)
r_asteroid_vec = zeros(3, dim_departures_trans1); 
v_asteroid_vec = zeros(3, dim_departures_trans1);
r_mars_vec = zeros(3, dim_arrive_trans1);     
v_mars_vec = zeros(3, dim_arrive_trans1);
r_earth_vec = zeros(3, dim_arrive_trans2);     
v_earth_vec = zeros(3, dim_arrive_trans2);

for idx_t = 1:dim_departures_trans1
    t_curr = mjd2000_departure_trans1(idx_t);

    [kep_a, ~, ~] = ephAsteroids(t_curr, id_asteroid);
    car_a = kepler2cartesian(kep_a', mu_sun);
    r_asteroid_vec(:, idx_t) = car_a(1:3);
    v_asteroid_vec(:, idx_t) = car_a(4:6);

    [kep_m, ~] = uplanet(t_curr, id_mars);
    car_m = kepler2cartesian(kep_m', mu_sun);
    r_mars_vec(:, idx_t) = car_m(1:3);
    v_mars_vec(:, idx_t) = car_m(4:6);

    [kep_e, ~] = uplanet(t_curr, id_earth);
    car_e = kepler2cartesian(kep_e', mu_sun);
    r_earth_vec(:, idx_t) = car_e(1:3);
    v_earth_vec(:, idx_t) = car_e(4:6);
end


for dep = 1:dim_departures_trans1

    r_dep_asteroid = r_asteroid_vec(:, dep);
    v_dep_asteroid = v_asteroid_vec(:, dep);


    for arr = 1:dim_arrive_trans1

        r_arr_mars = r_mars_vec(:, arr);
        v_arr_mars = v_mars_vec(:, arr);


        TOF = (mjd2000_arrive_trans1(arr) - mjd2000_departure_trans1(dep))*24*3600;
        if TOF < period_trans1_homann*0.3 || TOF > period_trans1_homann*2.1
            continue;
        end

        [~,P,E,ERROR,VI_trans1,VF_trans1] = lambertMR(r_dep_asteroid, r_arr_mars, TOF, mu_sun, 0,0,0,0);
        if ERROR ~= 0, continue; end

        rp_trans1 = norm(P/(1+E));
        if rp_trans1 < 0.2*AU
            continue;
        end

        deltaV_dep_trans1 = norm(VI_trans1(:) - v_dep_asteroid(:));


        for finish = 1:dim_arrive_trans2
            
            r_arr_earth = r_earth_vec(:, finish);
            v_arr_earth = v_earth_vec(:, finish);


            TOF = (mjd2000_arrive_trans2(finish) - mjd2000_arrive_trans1(arr))*24*3600;
            if TOF < period_trans2_homann*0.3 || TOF > period_trans2_homann*2.1
                continue;
            end

            [~,P_trans2,E_trans2,ERROR,VI_trans2,VF_trans2] = lambertMR(r_arr_mars, r_arr_earth, TOF, mu_sun, 0,0,0,0);
            if ERROR ~= 0, continue; end

            rp_trans2 = norm(P_trans2/(1+E_trans2));
            if rp_trans2 < 0.2*AU
                continue;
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
                continue;
            end

            rp = fzero(delta_fun, [r_min, 1e9]);

            v_pericenter_min = sqrt(mu_mars * (2/rp + v_min^2 / mu_mars));
            v_pericenter_sup = sqrt(mu_mars * (2/rp + v_sup^2 / mu_mars));
            delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);

            deltaV_tot(dep, arr, finish) = delta_v_pericenter + deltaV_dep_trans1 + deltaV_arr_trans2 ;

        end
        

    end

end


[deltaV_min, idx] = min(deltaV_tot(:), [], 'omitnan');
[dep_opt, arr_opt, finish_opt] = ind2sub(size(deltaV_tot), idx);

%% visual first evaluation


[cartesian_asteriod_trans, time_asteroid] = compute_asteroid_cartesian(id_asteroid, mjd2000=mjd2000_departure_trans1(dep_opt));
[cartesian_mars_trans, time_mars] = compute_planet_cartesian(id_mars, mjd2000=mjd2000_arrive_trans1(arr_opt));
[cartesian_earth_trans, time_earth] = compute_planet_cartesian(id_earth, mjd2000=mjd2000_arrive_trans2(finish_opt));


TOF_trans1 = (mjd2000_arrive_trans1(arr_opt) - mjd2000_departure_trans1(dep_opt))*24*3600;
[~,~,~,~,VI_trans1,VF_trans1,TPAR_trans1,THETA_trans1] = lambertMR(cartesian_asteriod_trans(1:3,1),cartesian_mars_trans(1:3,1),TOF_trans1,mu_sun,0,0,0,0);

position0 = [cartesian_asteriod_trans(1:3,1);VI_trans1'];
kepler_trans1 = cartesian2kepler(position0, mu_sun);
theta_start = kepler_trans1(6);
cartesian_trans1 = [];
for k = theta_start:0.01: (theta_start + THETA_trans1)
    kepler_trans1(6) = k;
    cartesian_trans1(:, end+1) = kepler2cartesian(kepler_trans1, mu_sun);
end

time_trans1 = linspace( mjd2000_departure_trans1(dep_opt), mjd2000_arrive_trans1(arr_opt), size(cartesian_trans1, 2));

TOF_trans2 = (mjd2000_arrive_trans2(finish_opt) - mjd2000_arrive_trans1(arr_opt))*24*3600;
[~,~,~,~,VI_trans2,VF_trans2,TPAR_trans2,THETA_trans2] = lambertMR(cartesian_mars_trans(1:3,1),cartesian_earth_trans(1:3,1),TOF_trans2,mu_sun,0,0,0,0);

position0_trans2 = [cartesian_mars_trans(1:3,1);VI_trans2'];
kepler_trans2 = cartesian2kepler(position0_trans2, mu_sun);
theta_start_trans2 = kepler_trans2(6);
cartesian_trans2 = [];
for k = theta_start_trans2:0.01: (theta_start_trans2 + THETA_trans2)
    kepler_trans2(6) = k;
    cartesian_trans2(:, end+1) = kepler2cartesian(kepler_trans2, mu_sun);
end

time_trans2 = linspace( mjd2000_arrive_trans1(arr_opt), mjd2000_arrive_trans2(finish_opt), size(cartesian_trans2, 2));

figure(2)
plot_orbit(cartesian_asteriod_trans,time_asteroid, plot_sun=true)
hold on
plot_orbit(cartesian_earth_trans, time_earth)
plot_orbit(cartesian_mars_trans, time_mars)
plot_orbit(cartesian_trans1, time_trans1)
plot_orbit(cartesian_trans2, time_trans2)

%% evaluation of the windows 

% mjd20002date(mjd2000_departure_trans1(dep_opt))
% mjd20002date(mjd2000_arrive_trans1(arr_opt))
% mjd20002date(mjd2000_arrive_trans2(finish_opt)) 

% now that we have an approximation of how the planets should be positioned
% we try to evaluate the synodic period in order to find the windows where
% the planets are positioned in the same way in the 30 years. 

n_asteroid = (2*pi) / period_asteroid;
n_mars = (2*pi) / period_mars;
n_earth = (2*pi) / period_earth;

T_synodic1 = ((2*pi) / abs(n_asteroid - n_mars)) / (3600*24); 
T_synodic2 = ((2*pi) / abs(n_asteroid - n_earth)) / (3600*24);
 
% due to the fact that the first synodic period is approximately 1414 days
% and the second synodic period is 502 days, the idea is to take a window
% of +-100 days every 1500 days. In this way the positions should be
% approximately positioned in the same way

mjd2000_departure_windows1 = mjd2000_departure_trans1(dep_opt) : 1500 : date2mjd2000(last_date);
mjd2000_departure_windows2 = mjd2000_departure_trans1(dep_opt) : -1500 : date2mjd2000(start_date);
mjd2000_departure_windows = [mjd2000_departure_windows2, mjd2000_departure_windows1(2:end)];

first_date_windows = NaN(numel(mjd2000_departure_windows), 1);
last_date_windows = NaN(numel(mjd2000_departure_windows), 1);
p = numel(mjd2000_departure_windows2);
m = numel(mjd2000_departure_windows1);
for k = p : -1 : 1
    first_date_windows(p+1-k,:) = mjd2000_departure_windows2(k) - k*50;
    last_date_windows(p+1-k,:) = mjd2000_departure_windows2(k) + k*50;
end

for k = 2:m
    first_date_windows(p +k -1, :) = mjd2000_departure_windows1(k) - k*50;
    last_date_windows(p +k -1,:) = mjd2000_departure_windows1(k) + k*50;
end

% evaluation of the ideal time of flight 

TOF_ideal_trans1 = (mjd2000_arrive_trans1(arr_opt) - mjd2000_departure_trans1(dep_opt)); 
TOF_ideal_trans2 = (mjd2000_arrive_trans2(finish_opt) - mjd2000_arrive_trans1(arr_opt));

deltaV_min_windows = NaN(numel(mjd2000_departure_windows), 1);
dates_opt_windows  = NaN(numel(mjd2000_departure_windows), 3); 
for t = 1:numel(mjd2000_departure_windows)
    mjd2000_departure_trans1 = first_date_windows(t) : 5 : last_date_windows(t);
    mjd2000_arrive_trans1   = (first_date_windows(t) + TOF_ideal_trans1) : 5 : (last_date_windows(t) + TOF_ideal_trans1);
    mjd2000_arrive_trans2    = (first_date_windows(t) + TOF_ideal_trans1 + TOF_ideal_trans2) : 5 : (last_date_windows(t) + TOF_ideal_trans1 + TOF_ideal_trans2);

    dim_departures_trans1 = numel(mjd2000_departure_trans1);
    dim_arrive_trans1    = numel(mjd2000_arrive_trans1);
    dim_arrive_trans2     = numel(mjd2000_arrive_trans2);

    deltaV_tot = NaN(dim_departures_trans1, dim_arrive_trans1, dim_arrive_trans2);

    for dep = 1:dim_departures_trans1

        [kep_dep,~, ~] = ephAsteroids( mjd2000_departure_trans1(dep), id_asteroid );

        cartesian_dep = kepler2cartesian(kep_dep', mu_sun);
        r_dep_asteroid = cartesian_dep(1:3);
        v_dep_asteroid = cartesian_dep(4:6);


        for arr = 1:dim_arrive_trans1

            [kep_arr, muSun] = uplanet(mjd2000_arrive_trans1(arr), id_mars);

            cartesian_arr = kepler2cartesian(kep_arr', muSun);
            r_arr_mars = cartesian_arr(1:3);
            v_arr_mars = cartesian_arr(4:6);


            TOF = (mjd2000_arrive_trans1(arr) - mjd2000_departure_trans1(dep))*24*3600;
            if TOF < period_trans1_homann*0.3 || TOF > period_trans1_homann*2.1
                continue;
            end

            [~,P,E,ERROR,VI_trans1,VF_trans1] = lambertMR(r_dep_asteroid, r_arr_mars, TOF, muSun, 0,0,0,0);
            if ERROR ~= 0, continue; end

            rp_trans1 = norm(P/(1+E));
            if rp_trans1 < 0.2*AU
                continue;
            end

            deltaV_dep_trans1 = norm(VI_trans1(:) - v_dep_asteroid(:));


            for finish = 1:dim_arrive_trans2
                [kep_arr, muSun] = uplanet(mjd2000_arrive_trans2(finish), id_earth);

                cartesian_arr = kepler2cartesian(kep_arr', muSun);
                r_arr_earth = cartesian_arr(1:3);
                v_arr_earth = cartesian_arr(4:6);


                TOF = (mjd2000_arrive_trans2(finish) - mjd2000_arrive_trans1(arr))*24*3600;
                if TOF < period_trans2_homann*0.3 || TOF > period_trans2_homann*2.1
                    continue;
                end

                [~,P_trans2,E_trans2,ERROR,VI_trans2,VF_trans2] = lambertMR(r_arr_mars, r_arr_earth, TOF, muSun, 0,0,0,0);
                if ERROR ~= 0, continue; end

                rp_trans2 = norm(P_trans2/(1+E_trans2));
                if rp_trans2 < 0.2*AU
                    continue;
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
                    continue;
                end

                rp = fzero(delta_fun, [r_min, 1e9]);

                v_pericenter_min = sqrt(mu_mars * (2/rp + v_min^2 / mu_mars));
                v_pericenter_sup = sqrt(mu_mars * (2/rp + v_sup^2 / mu_mars));
                delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);

                deltaV_tot(dep, arr, finish) = delta_v_pericenter + deltaV_dep_trans1 + deltaV_arr_trans2 ;

            end


        end

    end


    [deltaV_min_windows(t, :), idx] = min(deltaV_tot(:), [], 'omitnan');
    if ~isnan(deltaV_min_windows(t))
        [d_i, a_i, f_i] = ind2sub(size(deltaV_tot), idx);
        dates_opt_windows(t, :) = [mjd2000_departure_trans1(d_i), mjd2000_arrive_trans1(a_i), mjd2000_arrive_trans2(f_i)];
    end
end


[deltaV_global_min, best_win] = min(deltaV_min_windows, [], 'omitnan');
best_dates_calendar = [mjd20002date(dates_opt_windows(best_win, 1));
    mjd20002date(dates_opt_windows(best_win, 2));
    mjd20002date(dates_opt_windows(best_win, 3))];



 %% raffinamento con fmincon

x0 = [dates_opt_windows(best_win, 1), dates_opt_windows(best_win, 2), dates_opt_windows(best_win, 3)];
lb = x0 - 30;
ub = x0 + 30;

options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter', ...
    'FiniteDifferenceStepSize', 1e-6);

[x_opt, dv_opt] = fmincon(@(x) costFun(x, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU, period_trans1_homann, period_trans2_homann), ...
    x0, [], [], [], [], lb, ub, [], options);

% Conversione date e tempi di volo ottimi
date_dep_opt  = mjd20002date(x_opt(1));
date_arr1_opt = mjd20002date(x_opt(2));
date_arr2_opt = mjd20002date(x_opt(3));
TOF_opt1 = x_opt(2) - x_opt(1); % [giorni]
TOF_opt2 = x_opt(3) - x_opt(2); % [giorni]
TOF_opt  = x_opt(3) - x_opt(1); % [giorni]

% Valutazione dettagliata alla soluzione ottima x_opt (con tutti e 9 gli input)
[dv_opt, details] = costFun(x_opt, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU, period_trans1_homann, period_trans2_homann);

fprintf('\n--- RISULTATI OTTIMIZZAZIONE ---\n');
fprintf('Partenza Asteroide : %04d-%02d-%02d %02d:%02d:%02d\n', date_dep_opt);
fprintf('Flyby Marte        : %04d-%02d-%02d %02d:%02d:%02d\n', date_arr1_opt);
fprintf('Arrivo Terra       : %04d-%02d-%02d %02d:%02d:%02d\n', date_arr2_opt);
fprintf('ToF1 / ToF2 / Tot  : %.5f / %.5f / %.5f giorni\n', TOF_opt1, TOF_opt2, TOF_opt);
fprintf('dV_dep             : %.5f km/s\n', details.dV_dep);
fprintf('dV_GA (pericentro) : %.5f km/s (rp = %.5f km, quota hp = %.5f km)\n', details.dV_ga, details.rp, details.hp);
fprintf('dV_arr             : %.5f km/s\n', details.dV_arr);
fprintf('dV_totale          : %.5f km/s\n', dv_opt);


%% failed pga 
mu_earth = astroConstants(13);
r_mars = astroConstants(24);
failed_rp = (details.hp * 1.3) + r_mars; 
v_min = norm(details.v_inf_in);
u_vec = cross(details.v_inf_in, details.v_inf_out) / norm(cross(details.v_inf_in, details.v_inf_out));
dV_GA = details.v_pericenter_sup - details.v_pericenter_min;


v_pericenter_min = sqrt(mu_mars * (2/failed_rp + v_min^2 / mu_mars));
v_pericenter_sup = v_pericenter_min + dV_GA;

v_sup = sqrt(mu_mars * (-2/failed_rp + v_pericenter_sup^2 / mu_mars));

delta_hyp_GPA = asin(1 / (1 + failed_rp * v_min^2 / mu_mars)) + asin(1 / (1 + failed_rp * v_sup^2 / mu_mars));
dir_in = details.v_inf_in / norm(details.v_inf_in);
dir_out = dir_in* cos(delta_hyp_GPA) + cross(u_vec, dir_in)*sin(delta_hyp_GPA) + u_vec*dot(u_vec,dir_in)*(1-cos(delta_hyp_GPA));
v_inf_out_failedGA = v_sup * dir_out;

[kep_failedGA_mars,~] = uplanet(x_opt(2), id_mars);
[kep_failedGA_earth,~] = uplanet(x_opt(3), id_earth);

cartesian_failedGA_mars = kepler2cartesian(kep_failedGA_mars', mu_sun);
cartesian_failedGA_earth = kepler2cartesian(kep_failedGA_earth', mu_sun);
cartesian_0 = [cartesian_failedGA_mars(1:3); v_inf_out_failedGA + cartesian_failedGA_mars(4:6)];
time = linspace(0, TOF_opt2*24*3600, 10000);
cartesian_failedGA_satellite = compute_cartesian(cartesian_0, time, mu_sun);
distance_earth_satellite = norm(cartesian_failedGA_earth(1:3) - cartesian_failedGA_satellite(1:3, end))


 %% anonymous / local function

function [dv, details] = costFun(x, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU, period_trans1_homann, period_trans2_homann)

    % 1. Inizializzazione immediata della struct (evita errori nei return anticipati)
    details = struct();

    [kep_dep, ~, ~] = ephAsteroids(x(1), id_asteroid);
    cartesian_dep  = kepler2cartesian(kep_dep', mu_sun);
    r_dep_asteroid = cartesian_dep(1:3);
    v_dep_asteroid = cartesian_dep(4:6);

    [kep_arr, muSun] = uplanet(x(2), id_mars);
    cartesian_arr = kepler2cartesian(kep_arr', muSun);
    r_arr_mars    = cartesian_arr(1:3);
    v_arr_mars    = cartesian_arr(4:6);

    TOF = (x(2) - x(1)) * 86400; % [s]
    if TOF < period_trans1_homann * 0.3  || TOF > period_trans1_homann * 2.1 
        dv = 1e3;
        return;
    end

    [~, P, E, ERROR, VI_trans1, VF_trans1] = lambertMR(r_dep_asteroid, r_arr_mars, TOF, muSun, 0,0,0,0);
    if ERROR ~= 0 || norm(P / (1 + E)) < 0.2 * AU
        dv = 1e3;
        return;
    end

    deltaV_dep_trans1 = norm(VI_trans1(:) - v_dep_asteroid(:));

    [kep_arr, muSun] = uplanet(x(3), id_earth);
    cartesian_arr = kepler2cartesian(kep_arr', muSun);
    r_arr_earth   = cartesian_arr(1:3);
    v_arr_earth   = cartesian_arr(4:6);

    TOF2 = (x(3) - x(2)) * 86400; % [s]
    if TOF2 < period_trans2_homann * 0.3  || TOF2 > period_trans2_homann * 2.1 
        dv = 1e3;
        return;
    end

    [~, P_trans2, E_trans2, ERROR2, VI_trans2, VF_trans2] = lambertMR(r_arr_mars, r_arr_earth, TOF2, muSun, 0,0,0,0);
    if ERROR2 ~= 0 || norm(P_trans2 / (1 + E_trans2)) < 0.2 * AU
        dv = 1e3;
        return;
    end

    deltaV_arr_trans2 = norm(v_arr_earth(:) - VF_trans2(:));

    v_min_vec = VF_trans1(:) - v_arr_mars(:);
    v_sup_vec = VI_trans2(:) - v_arr_mars(:);
    v_min = norm(v_min_vec);
    v_sup = norm(v_sup_vec);

    delta_hyp_GPA = acos(dot(v_min_vec, v_sup_vec) / (v_sup * v_min));

    r_mars = astroConstants(24);
    r_min  = r_mars + 150;

    delta_fun = @(rp) asin(1 / (1 + rp * v_min^2 / mu_mars)) + ...
                      asin(1 / (1 + rp * v_sup^2 / mu_mars)) - delta_hyp_GPA;

    if delta_fun(r_min) <= 0 || delta_fun(1e9) >= 0
        dv = 1e3;
        return;
    end

    rp = fzero(delta_fun, [r_min, 1e9]);

    v_pericenter_min   = sqrt(mu_mars * (2/rp + v_min^2 / mu_mars));
    v_pericenter_sup   = sqrt(mu_mars * (2/rp + v_sup^2 / mu_mars));
    delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);

    dv = delta_v_pericenter + deltaV_dep_trans1 + deltaV_arr_trans2;

    % 2. Popolamento dei campi della struct per report e grafici finali
    details.rp        = rp;
    details.hp        = rp - r_mars;
    details.dV_dep    = deltaV_dep_trans1;
    details.dV_ga     = delta_v_pericenter;
    details.dV_arr    = deltaV_arr_trans2;
    details.v_inf_in  = v_min_vec;
    details.v_inf_out = v_sup_vec;
    details.delta_deg = rad2deg(delta_hyp_GPA);
    details.VI_trans1 = VI_trans1(:);
    details.VI_trans2 = VI_trans2(:);
    details.v_pericenter_min = v_pericenter_min;
    details.v_pericenter_sup = v_pericenter_sup;


end