%
% Created on nov 27 2026
%

clc; close all; clear all; 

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

% -------------------------------------
% Visualize the initial trajectories of the bodies
% -------------------------------------
start_date = [2030, 1, 1, 0, 0, 0];
start_date_mjd2000 = date2mjd2000(start_date);

[cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, start_date_mjd2000);
[cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, start_date_mjd2000);
[cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, start_date_mjd2000);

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


last_date_asteroid = mjd20002date(start_date_mjd2000 + period_asteroid/(24*60*60));
last_date_mars = mjd20002date(start_date_mjd2000 + period_mars/(24*60*60));


% -------------------------------------
% Initial evaluation of deltaVs in order to find a window 
% -------------------------------------

% [deltaV_tot,deltaV_dep, deltaV_arr, mjd2000_departure, mjd2000_arrive] = transfer_cost(start_date, last_date_mars, start_date, last_date_asteroid, nan, id_mars, id_asteroid, nan, 10000000);
% 

% Our aim in this part is to evaluate the first delta_V, which is the
% delta_V of the departure date. 

mjd2000_departure_trans1 = date2mjd2000(start_date) : 30 : date2mjd2000(last_date_asteroid);
mjd2000_arrive_trans1   = date2mjd2000(start_date) : 30 : date2mjd2000(last_date_asteroid);
dim_departures_trans1 = numel(mjd2000_departure_trans1);
dim_arrive_trans1    = numel(mjd2000_arrive_trans1);

deltaV_tot = [];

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

        [~,~,~,ERROR,VI_trans1,VF_trans1] = lambertMR(r_dep_asteroid, r_arr_mars, TOF, muSun, 0,0,0,0);
        if ERROR ~= 0, continue; end

        deltaV_dep_trans1 = norm(VI_trans1(:) - v_dep_asteroid(:));

        date_arr_trans1 = mjd20002date(mjd2000_arrive_trans1(arr));
        last_date_earth = mjd20002date(mjd2000_arrive_trans1(arr) + period_earth/(24*60*60));

        mjd2000_departure_trans2 = date2mjd2000(date_arr_trans1) : 30 : date2mjd2000(last_date_earth);
        mjd2000_arrive_trans2    = date2mjd2000(date_arr_trans1) : 30 : date2mjd2000(last_date_earth);
        dim_departures_trans2 = numel(mjd2000_departure_trans2);
        dim_arrive_trans2     = numel(mjd2000_arrive_trans2);

        
        for start = 1:dim_departures_trans2

            [kep_dep, muSun] = uplanet(mjd2000_departure_trans2(start), id_mars);

            cartesian_dep = kepler2cartesian(kep_dep', muSun);
            r_dep_mars = cartesian_dep(1:3);
            v_dep_mars = cartesian_dep(4:6);


            for finish = 1:dim_arrive_trans2
                [kep_arr, muSun] = uplanet(mjd2000_arrive_trans2(finish), id_earth);

                cartesian_arr = kepler2cartesian(kep_arr', muSun);
                r_arr_earth = cartesian_arr(1:3);
                v_arr_earth = cartesian_arr(4:6);


                TOF = (mjd2000_arrive_trans1(finish) - mjd2000_departure_trans1(start))*24*3600;

                [~,~,~,ERROR,VI_trans2,VF_trans2] = lambertMR(r_dep_mars, r_arr_earth, TOF, muSun, 0,0,0,0);
                if ERROR ~= 0, continue; end


                deltaV_arr_trans2 = norm(v_arr_earth(:) - VF_trans2(:));

                v_min_vec = VF_trans1(:) - v_arr_mars(:);
                v_sup_vec = VI_trans2(:) - v_arr_mars(:);
                v_min = norm(v_min_vec);
                v_sup = norm(v_sup_vec);

                delta_hyp_GPA  = acos(dot(v_min_vec, v_sup_vec) / (norm(v_sup_vec)*norm(v_min_vec)));


                fun = @(x) [1 + (x(1)*v_min^2)/mu_mars - 1/(sin(x(2)/2)); 1 + (x(1)*v_sup^2)/mu_mars - 1/(sin(x(3)/2)); delta_hyp_GPA - x(2)/2 - x(3)/2];
                x0 = [7000, 0.1, 0.1];
                x = fsolve(fun, x0);

                rp = x(1);
                delta_hyp_min = (x(2));
                delta_hyp_sup = (x(3));

                e_min = 1 / sin(delta_hyp_min /2);
                e_sup = 1 / sin(delta_hyp_sup /2);
                a_min = -mu_mars / v_min^2; 
                a_sup = -mu_mars / v_sup^2; 

                v_pericenter_min = sqrt(mu_mars*(2/rp - 1/a_min));
                v_pericenter_sup = sqrt(mu_mars*(2/rp - 1/a_sup));

                delta_v_pericenter = v_pericenter_sup - v_pericenter_min;

                deltaV_tot(end + 1, 1) = delta_v_pericenter + deltaV_dep_trans1 + deltaV_arr_trans2 ;

            end
        end


    end

end


[deltaV_min, idx] = min(deltaV_tot(:));
% [dep_opt, arr_opt] = ind2sub(size(deltaV_tot), idx);








