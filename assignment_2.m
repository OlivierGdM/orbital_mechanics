%
% Created on nov 27 2026
%


% -------------------------------------
% Simulation parameters
% -------------------------------------
iterations_per_period = 1000;

mu_E = om_functions.astroConstants(13);     % Earth's planetary constant
J_2E = astroConstants(9);                   % Earth's gravitational field constant
R_E = astroConstants(23);                   % Earth's mean radius
omega_E = 2*pi/(astroConstants(53)*3600);   % Earth's rotation angular velocity rad/s



% -------------------------------------
% 1. Nominal orbit
% -------------------------------------

% kepler = [sm_axis; eccentricity; inclination; raan; arg_pericentre; position];
keplerian_0 = [6756.7013; 0.0199; deg2rad(79); 0; 0; 0];

% date = [year, month, day, hour, minute, second]
initial_date = [2036, 01, 14, 7, 25, 50];



% -------------------------------------
% 2. Ground track
% -------------------------------------

% Propagate the unperturbated and perturbated orbit in cartesian coordinates
propagation_time = 10; % days (unit=5) % To be adjusted to more adequate time if needed
period = 2 * pi / sqrt(mu_E / keplerian_0(1)^3);

time = general_functions.time_linspace(propagation_time, period, iterations_per_period, 5); % units: periods (1), days (5) 

cartesian_0 = general_functions.kepler2cartesian(keplerian_0, mu_E);

cartesian_unperturbated = trajectories.compute_cartesian(cartesian_0, time, mu_E);
cartesian_perturbated = trajectories.compute_cartesian_J2(cartesian_0, time, mu_E, J_2E, R_E); % To be modified once we add the drag perturbation

% Calculate the corresponding ground track
greenwich_alpha_0 = 0; % Needs to be calculated using initial date or found somewhere

[~, ~, latitude_unperturbated, longitude_unperturbated] = trajectories.compute_ground_track(cartesian_unperturbated, greenwich_alpha_0, time, omega_E);
[~, ~, latitude_perturbated, longitude_perturbated] = trajectories.compute_ground_track(cartesian_perturbated, greenwich_alpha_0, time, omega_E);

% Plot the ground track
figure()
general_functions.plot_ground_track(latitude_unperturbated, longitude_unperturbated)
hold on
general_functions.plot_ground_track(latitude_perturbated, longitude_perturbated)
hold off



% -------------------------------------
% 3. Propagate the unperturbated and perturbated orbit using Gauss' planetary equations
% -------------------------------------

% keplerian_unperturbated = general_functions.compute_gauss(keplerian_0, time, mu_E);
% keplerian_perturbated = trajectories.compute_gauss_J2(keplerian_0, time, mu_E, J_2E, R_E);



% -------------------------------------
% 4. Plot the history of the keplerian elements
% -------------------------------------



% -------------------------------------
% 5. Plot the evolution of the orbit
% -------------------------------------

figure()
general_functions.plot_orbit(cartesian_unperturbated, displayed_periods=1, iterations_per_period=iterations_per_period, plot_earth=true)
hold on
general_functions.plot_orbit(cartesian_perturbated)
hold off



