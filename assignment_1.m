%
% Created on nov 27 2026
%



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

start_date = time_conversion.date2mjd2000([2030, 1, 1, 0, 0, 0]);

[cartesian_asteriod, time_asteroid] = trajectories.compute_asteroid_cartesian(id_asteroid, start_date);
[cartesian_earth, time_earth] = trajectories.compute_planet_cartesian(id_earth, start_date);
[cartesian_mars, time_mars] = trajectories.compute_planet_cartesian(id_mars, start_date);


general_functions.plot_orbit(cartesian_asteriod, plot_sun=true)
hold on
general_functions.plot_orbit(cartesian_earth)
hold on
general_functions.plot_orbit(cartesian_mars)





