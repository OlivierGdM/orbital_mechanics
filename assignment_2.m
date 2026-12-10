%
% Created on nov 27 2026
%
% clc; clear all; close all;
addpath("./general_functions");
addpath("./om_functions");
addpath("./trajectories");
addpath("./time_conversion");

% -------------------------------------
% Simulation parameters and physics constants
% -------------------------------------

iterations_per_period = 1000;
iterations_per_period_long = 50;
diagram_resolution = 15;

mu_E = astroConstants(13);                  % Earth's planetary constant
J_2E = astroConstants(9);                   % Earth's gravitational field constant
R_E = astroConstants(23);                   % Earth's mean radius
omega_E = 2*pi/(astroConstants(53)*3600);   % Earth's rotation angular velocity rad/s

c_D = 2.1;                                  % Coefficient of drag 
surface_mass = 0.014707;                    % Area over mass ratio (m^2/kg)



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

% To do:
% - Decide on the best display times for the plots
% - Make plots more beautiful
% - Refine plot presentation (title, etc.)

period = 2 * pi / sqrt(mu_E / keplerian_0(1)^3); % seconds

displayed_times = [period, 10*period, 60*period]; % seconds

% Propagate the unperturbed and perturbed orbit in cartesian coordinates, once, for the longest display time possible
propagation_time = max(displayed_times); 
time = time_linspace(propagation_time, period, iterations_per_period, 2); % units: seconds (2)

cartesian_0 = kepler2cartesian(keplerian_0, mu_E);

cartesian_unperturbed = compute_cartesian(cartesian_0, time, mu_E);
cartesian_perturbed = compute_cartesian_perturbed(cartesian_0, time, mu_E, J_2E, R_E, surface_mass, c_D, omega_E); % To be modified once we add the drag perturbation

% Calculate the corresponding ground track
greenwich_alpha_0 = 0; % To do: needs to be calculated using initial date or found somewhere

[~, ~, latitude_unperturbed, longitude_unperturbed] = compute_ground_track(cartesian_unperturbed, greenwich_alpha_0, time, omega_E);
[~, ~, latitude_perturbed, longitude_perturbed] = compute_ground_track(cartesian_perturbed, greenwich_alpha_0, time, omega_E);

% Plot the ground track limited to each relevant time chosen
for k = 1:size(displayed_times, 2)
    max_index = ceil(displayed_times(k) / period * iterations_per_period);
    figure('Color', 'w');

    % Unperturbed orbit (Red)
    plot_ground_track(latitude_unperturbed, longitude_unperturbed, ...
        max_index=max_index, plot_earth=true, color='r', label='Unperturbed');

    % Perturbed orbit (Green)
    plot_ground_track(latitude_perturbed, longitude_perturbed, ...
        max_index=max_index, plot_earth=true, color='g', label='Perturbed');

    hold off
end



% -------------------------------------
% 3. Propagate the unperturbed and perturbed orbit using Gauss' planetary equations, once, for the longest display time possible
% -------------------------------------

keplerian_unperturbed = compute_gauss(keplerian_0, time, mu_E);
keplerian_perturbed = compute_gauss_perturbed(keplerian_0, time, mu_E, J_2E, R_E, surface_mass, c_D, omega_E);



% -------------------------------------
% 4. Plot the history of the keplerian elements
% -------------------------------------

% To do:
% - Refine plots
% - Maybe should create a function instead of copy pasting 6 times the same thing 
% - Maybe replace elapsed time with actual time by adding initial_date or convert to other time unit (days or periods)
% - Think about limiting the plots in time, if needed, using the previously defined displayed_times
% - Convert chad radians to virgin degrees 
% - Calculate the relative error between the two propagation modes
% - Calculate the computational time difference between the two
% - Eventually find other criteria for comparing the two
% - Refine plots presentation (title, etc.)


keplerian_from_cartesian_perturbed = cartesian2kepler(cartesian_perturbed, mu_E);

% Semi-major axis
figure(4)
axis equal
plot(time, keplerian_from_cartesian_perturbed(1, :))
hold on
plot(time, keplerian_perturbed(1, :))
hold off
xlabel('Elapsed time (s)'); 
ylabel('Semi-major axis (km)'); 
title('Comparison of the semi-major axis evolution over time');

% Eccentricity
figure(5)
plot(time, keplerian_from_cartesian_perturbed(2, :))
hold on
plot(time, keplerian_perturbed(2, :))
hold off
xlabel('Elapsed time (s)'); 
ylabel('Eccentricity'); 
title('Comparison of the eccentricity evolution over time');

% Inclination
figure(6)
plot(time, keplerian_from_cartesian_perturbed(3, :))
hold on
plot(time, keplerian_perturbed(3, :))
hold off
xlabel('Elapsed time (s)'); 
ylabel('Inclination (rad)'); 
title('Comparison of the inclination evolution over time');

% Right ascension of the ascending node
keplerian_from_cartesian_perturbed(4, :) = unwrap(keplerian_from_cartesian_perturbed(4, :));
figure(7)
plot(time, keplerian_from_cartesian_perturbed(4, :))
hold on
plot(time, keplerian_perturbed(4, :))
hold off
xlabel('Elapsed time (s)'); 
ylabel('RAAN (rad)'); 
title('Comparison of the right ascension of the ascending node evolution over time');

% Argument of pericentre
keplerian_from_cartesian_perturbed(5, :) = unwrap(keplerian_from_cartesian_perturbed(5, :));
figure(8)
plot(time, keplerian_from_cartesian_perturbed(5, :))
hold on
plot(time, keplerian_perturbed(5, :))
hold off
xlabel('Elapsed time (s)'); 
ylabel('Argument of pericentre (rad)'); 
title('Comparison of the argument of pericentre evolution over time');



%% -------------------------------------
% 5. Plot the evolution of the orbit
% -------------------------------------
orbit_display_length = 1; % e.g., months (unit 6) or periods (unit 1)
time_orbit = time_linspace(orbit_display_length, period, iterations_per_period_long, 6); % units: years (7), months (6), days (5), periods (1)

% Propagate perturbed trajectory over the long analysis window
cartesian_perturbed_long = compute_cartesian_perturbed(cartesian_0, time_orbit, mu_E, J_2E, R_E, surface_mass, c_D, omega_E);

figure('Color', 'w', 'Name', '3D Orbit Evolution');

% Plot 1 period of the unperturbed orbit as a fixed black reference line
plot_orbit(cartesian_unperturbed, [], ...
    displayed_periods=1, iterations_per_period=iterations_per_period, ...
    plot_earth=true, color='r', line_style='--', label='Unperturbed (nominal)');

hold on;

% Plot the perturbed orbit with time-dependent color gradient and colorbar
plot_orbit(cartesian_perturbed_long, time_orbit, ...
    time_unit="days", label='Perturbed evolution');

hold off;



% -------------------------------------
% 6. Sensitivity analysis of perturbed orbit
% -------------------------------------

% Long to calculate. To speed up testing, comment out the whole section or change to other unit
analysis_length = 1; % e.g., months (unit 6) or periods (unit 1)
time_stability = time_linspace(analysis_length, period, iterations_per_period_long, 1); % units: years (7), months (6), days (5), periods (1)

% To do:
% - Refine plot presentation (title, etc.)

% Variations of -20% +80% of initial semi-major axis (Modified form +-50% suggested in the assignment as most values were invalid)
sm_axis_window = linspace(0.8*keplerian_0(1), 1.8*keplerian_0(1), diagram_resolution);
% Variations of +- 50% of initial inclination
inclination_window = linspace(0.5*keplerian_0(3), 1.5*keplerian_0(3), diagram_resolution);

eccentricity_variation = compute_stability_map(sm_axis_window, inclination_window, keplerian_0(2), time_stability, mu_E, J_2E, R_E, surface_mass, c_D, omega_E,  2); % eccentricity: 2
inclination_variation = compute_stability_map(sm_axis_window, inclination_window, keplerian_0(2), time_stability, mu_E, J_2E, R_E, surface_mass, c_D, omega_E, 3); % inclination: 3

% Plot the stability maps
figure()
tiles = tiledlayout(1,2);

% Eccentricity variations
nexttile
e_map = imagesc(sm_axis_window, inclination_window, eccentricity_variation);
set(e_map, 'AlphaData', ~isnan(eccentricity_variation)) % Make NaN cells transparent
set(gca, 'Color', 'k');                                 % Make background black
axis xy
colormap(gca, 'parula')
colorbar
% clim([0, 100])
xlabel('Initial semi-major axis'); 
ylabel('Initial inclination');
title('Eccentricity variations');

% Inclination variations
nexttile
i_map = imagesc(sm_axis_window, inclination_window, inclination_variation);
set(i_map, 'AlphaData', ~isnan(inclination_variation))  % Make NaN cells transparent
set(gca, 'Color', 'k');                                 % Make background black
axis xy
colorbar
% clim([0, 100])
xlabel('Initial semi-major axis'); 
ylabel('Initial inclination'); 
title('Inclination variations');



%% -------------------------------------
% 7. Filtering of high frequencies
% -------------------------------------

% the idea is to filter the high-frequences oscillations using a filter, as
% suggested in the slides. 

kep_perturbed_filter = movmean(keplerian_perturbed, 500, 2);
kepFcar_perturbed_filter = movmean(keplerian_from_cartesian_perturbed, 500, 2);

% Semi-major axis
figure(11)
axis equal
plot(time, kepFcar_perturbed_filter(1, :))
hold on
plot(time, kep_perturbed_filter(1, :))
hold off
xlabel('Elapsed time (s)'); 
ylabel('Semi-major axis (km)'); 
title('Comparison of the semi-major axis evolution over time');

% it remains to plot the other keplerian parameters, but as we can see,
% with a filter of the mean of 500 samples over a complete set of 60000
% values is already a good approximation.