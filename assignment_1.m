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


% -------------------------------------
% Visualize the initial trajectories of the bodies
% -------------------------------------

start_date = date2mjd2000([2030, 1, 1, 0, 0, 0]);

[cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, start_date);
[cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, start_date);
[cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, start_date);


plot_orbit(cartesian_asteriod, plot_sun=true)
hold on
plot_orbit(cartesian_earth)
hold on
plot_orbit(cartesian_mars)





