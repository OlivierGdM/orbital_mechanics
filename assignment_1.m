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

start_date = date2mjd2000([2030, 1, 1, 0, 0, 0]);

[cartesian_asteriod, time_asteroid] = compute_asteroid_cartesian(id_asteroid, start_date);
[cartesian_earth, time_earth] = compute_planet_cartesian(id_earth, start_date);
[cartesian_mars, time_mars] = compute_planet_cartesian(id_mars, start_date);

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


last_date_asteroid = mjd20002date(start_date + period_asteroid/(24*60*60));
last_date_mars = mjd20002date(start_date + period_mars/(24*60*60));


