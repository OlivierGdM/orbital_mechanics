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

[deltaV_tot,deltaV_dep, deltaV_arr, mjd2000_departure, mjd2000_arrive] = transfer_cost(start_date, last_date_mars, start_date, last_date_asteroid, nan, id_mars, id_asteroid, nan, 10000000);

[deltaV_min, idx] = min(deltaV_dep(:));
[dep_opt, arr_opt] = ind2sub(size(deltaV_tot), idx);

date_dep = mjd20002date(mjd2000_departure(dep_opt));
date_arr = mjd20002date(mjd2000_arrive(arr_opt));

% [kep_asteroid_dep, mass, M] = ephAsteroids( mjd2000_departure(dep_opt), id_asteroid );
% [kep_mars,ksun] = uplanet(mjd2000_arrive(arr_opt), 4);
% TOF = (mjd2000_arrive(arr_opt) - mjd2000_departure(dep_opt))*24*3600;
% cartesian_ast_dep = kepler2cartesian(kep_asteroid_dep, mu);
% cartesian_mrs_arr = kepler2cartesian(kep_mars, mu_sun);
% 
% [A,P,E,ERROR,VI,VF,TPAR,THETA] = lambertMR(cartesian_ast_dep(1:3),cartesian_mrs_arr(1:3),TOF,mu_sun,0,0,0,0);
% cartesian_transfer1 = [cartesian_ast_dep(1:3); VI'];
% kepler_transfer1 = cartesian2kepler(cartesian_transfer1, mu_sun);
% 


