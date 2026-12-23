%
% Created on nov 27 2026
%

clc; clear all; close all;
addpath("./general_functions");
addpath("./om_functions");
addpath("./trajectories");
addpath("./time_conversion");

set(0, 'DefaultFigureVisible', 'off');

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

period = 2 * pi / sqrt(mu_E / keplerian_0(1)^3); % seconds

displayed_times = [period, 10*period, 20*period, 60*period]; % seconds

% Propagate the unperturbed and perturbed orbit in cartesian coordinates, once, for the longest display time possible
propagation_time = max(displayed_times); 
time = time_linspace(propagation_time, period, iterations_per_period, 2); % units: seconds (2)

cartesian_0 = kepler2cartesian(keplerian_0, mu_E);

tic;
cartesian_unperturbed = compute_cartesian(cartesian_0, time, mu_E);
cartesian_perturbed = compute_cartesian_perturbed(cartesian_0, time, mu_E, J_2E, R_E, surface_mass, c_D, omega_E); % To be modified once we add the drag perturbation
cartesian_cpu_time = toc;

% Calculate the corresponding ground track
greenwich_alpha_0 = 0; % To do: needs to be calculated using initial date or found somewhere

[~, ~, latitude_unperturbed, longitude_unperturbed] = compute_ground_track(cartesian_unperturbed, greenwich_alpha_0, time, omega_E);
[~, ~, latitude_perturbed, longitude_perturbed] = compute_ground_track(cartesian_perturbed, greenwich_alpha_0, time, omega_E);

% Plot the ground track limited to each relevant time chosen
for k = 1:size(displayed_times, 2)
    max_index = ceil(displayed_times(k) / period * iterations_per_period);
    figure('Name', 'Ground track', 'Color', 'w');

    % Unperturbed orbit (Red)
    plot_ground_track(latitude_unperturbed, longitude_unperturbed, ...
        max_index=max_index, plot_earth=true, color='r', label='Unperturbed');

    hold on
    % Perturbed orbit (Green)
    plot_ground_track(latitude_perturbed, longitude_perturbed, ...
        max_index=max_index, plot_earth=true, color='g', label='Perturbed');

    hold off
end



% -------------------------------------
% 3. Propagate the unperturbed and perturbed orbit using Gauss' planetary equations, once, for the longest display time possible
% -------------------------------------

tic;
keplerian_unperturbed = compute_gauss(keplerian_0, time, mu_E);
keplerian_perturbed = compute_gauss_perturbed(keplerian_0, time, mu_E, J_2E, R_E, surface_mass, c_D, omega_E);
gauss_cpu_time = toc;


% -------------------------------------
% 4. Plot the history of the keplerian elements
% -------------------------------------

% Convert cartesian propagated into keplerian elements
keplerian_from_cartesian_unperturbed = cartesian2kepler(cartesian_unperturbed, mu_E);
keplerian_from_cartesian_perturbed = cartesian2kepler(cartesian_perturbed, mu_E);

% Calculate differences in propagation modes
propagation_differences_unperturbed = zeros(size(keplerian_from_cartesian_unperturbed));
propagation_differences_perturbed = zeros(size(keplerian_from_cartesian_perturbed));

propagation_differences_unperturbed(1:2, :) = abs(keplerian_from_cartesian_unperturbed(1:2, :) - keplerian_unperturbed(1:2, :));
propagation_differences_perturbed(1:2, :) = abs(keplerian_from_cartesian_perturbed(1:2, :) - keplerian_perturbed(1:2, :));

propagation_differences_unperturbed(3:6, :) = abs(rad2deg(atan2(sin(keplerian_from_cartesian_unperturbed(3:6, :) - keplerian_unperturbed(3:6, :)), ...
                                                                cos(keplerian_from_cartesian_unperturbed(3:6, :) - keplerian_unperturbed(3:6, :)))));
propagation_differences_perturbed(3:6, :) = abs(rad2deg(atan2(sin(keplerian_from_cartesian_perturbed(3:6, :) - keplerian_perturbed(3:6, :)), ...
                                                              cos(keplerian_from_cartesian_perturbed(3:6, :) - keplerian_perturbed(3:6, :)))));

% Unwrap angular values and convert radians to degrees
kep_gauss_plot = keplerian_perturbed;
kep_cart_plot  = keplerian_from_cartesian_perturbed;

for k = 4:6
    kep_gauss_plot(k, :) = unwrap(kep_gauss_plot(k, :));
    kep_cart_plot(k, :)  = unwrap(kep_cart_plot(k, :));
end
kep_gauss_plot(3, :) = atan2(sin(kep_gauss_plot(3, :)), cos(kep_gauss_plot(3, :)));
kep_cart_plot(3, :)  = atan2(sin(kep_cart_plot(3, :)), cos(kep_cart_plot(3, :)));

kep_gauss_plot(3:6, :) = rad2deg(kep_gauss_plot(3:6, :));
kep_cart_plot(3:6, :)  = rad2deg(kep_cart_plot(3:6, :));

% Filter the values to extract secular evolution (section 7)
filter_width = 2*period;

kep_filtered = movmean(kep_gauss_plot, filter_width, 2, 'Endpoints', 'shrink');

% Prepare plot titles and axes
time_days = time /3600 /24;

labels_y = {'[km]', '[-]', '[deg]', ...
            '[deg]', '[deg]', '[deg]'};
titles_p = {'Semi-major axis (a)', 'Eccentricity (e)', 'Inclination (i)', ...
            'RAAN (\Omega)', 'Argument of Pericentre (\omega)', 'True Anomaly (\theta)'};

% Plot the propagation methods comparison
figure('Name', 'Propagation methods comparison');
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, 'Comparison of Cartesian and Gaussian propagation methods');

for k = 1:6
    nexttile; 
    p1 = plot(time_days, propagation_differences_unperturbed(k, :), '-', 'Color', '#005187', 'LineWidth', 0.8);
    p1.Color = [p1.Color(1:3), 0.7];
    hold on;
    p2 = plot(time_days, propagation_differences_perturbed(k, :), '-', 'Color', '#00B4D8', 'LineWidth', 0.8);
    p2.Color = [p2.Color(1:3), 0.8];
    hold off;
    
    grid on;
    xlabel('Time [days]');
    ylabel(labels_y{k});
    title(titles_p{k});
    xlim([0, max(time_days)]);
end

lgd = legend([p1, p2], {'Unperturbed propagation', 'Perturbed propagation'}, 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';

% Plot the keplerian elements evolution
figure('Name', 'Keplerian elements evolution');
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, 'Evolution of keplerian elements with time');

for k = 1:6
    nexttile;
    p1 = plot(time_days, kep_cart_plot(k, :), '-', 'Color', '#005187', 'LineWidth', 0.8);
    p1.Color = [p1.Color(1:3), 0.7];
    hold on;
    p2 = plot(time_days, kep_gauss_plot(k, :), '-.', 'Color', '#00B4D8', 'LineWidth', 0.7);
    p2.Color = [p2.Color(1:3), 0.8];
    hold on;
    p3 = plot(time_days, kep_filtered(k, :), '-', 'Color', '#FF6B00', 'LineWidth', 1);
    p3.Color = [p3.Color(1:3), 0.7];
    hold off;
    
    grid on;
    xlabel('Time [days]');
    ylabel(labels_y{k});
    title(titles_p{k});
    xlim([0, max(time_days)]);
end

lgd = legend([p1, p2, p3], {'Cartesian propagation', 'Gaussian propagation', 'Secular trend'}, 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';



% -------------------------------------
% 5. Plot the evolution of the orbit
% -------------------------------------

orbit_display_length = 3;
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

% Very long to calculate. To speed up testing, just load the obtained results
should_load = true;
analysis_length = 1; % e.g., months (unit 6) or periods (unit 1)
time_stability = time_linspace(analysis_length, period, iterations_per_period_long, 7); % units: years (7), months (6), days (5), periods (1)

if should_load
    load('stability_maps.mat');
else
    % Variations of -50% +50% of initial semi-major axis and inclination
    sm_axis_window = linspace(0.5*keplerian_0(1), 1.5*keplerian_0(1), diagram_resolution);
    inclination_window = linspace(0.5*keplerian_0(3), 1.5*keplerian_0(3), diagram_resolution);

    stability_maps = compute_stability_map(sm_axis_window, inclination_window, keplerian_0(2), time_stability, mu_E, J_2E, R_E, surface_mass, c_D, omega_E);
    save("stability_maps.mat", "stability_maps", "sm_axis_window", "inclination_window");
end

inclination_window_plot = rad2deg(inclination_window);
eccentricity_variation = stability_maps(:, :, 2);
inclination_variation = rad2deg(stability_maps(:, :, 3));

% Plot the stability maps
figure('Name', 'Stability maps');
t = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, 'Stability of keplerian elements depending on initial orbital parameters');

cmap = [linspace(0.05, 1, 128)', linspace(0.25, 1, 128)', linspace(0.75, 1, 128)'; ...
        linspace(1, 0.75, 128)', linspace(1, 0.10, 128)', linspace(1, 0.10, 128)'];

% Eccentricity variations
nexttile
e_map = imagesc(sm_axis_window, inclination_window_plot, eccentricity_variation);
set(e_map, 'AlphaData', ~isnan(eccentricity_variation)) % Make NaN cells transparent
set(gca, 'Color', 'k');                                 % Make background black
axis xy
% Set colormap to limit the impact of aberrant column 4 (100%)
colormap(gca, cmap)
limit = max(abs(eccentricity_variation(:)));
clim([-limit, limit])
cb = colorbar;
% cb.Ticks=[3, 6, 9, 12, 15];
% cb.TickLabels = {'3', '6', '9', '12', '≥ 15 '};
cb.Label.String = "[-]";
xlabel('Initial semi-major axis [km]'); 
ylabel('Initial inclination [deg]');
title('Eccentricity variations');

% Inclination variations
nexttile
i_map = imagesc(sm_axis_window, inclination_window_plot, inclination_variation);
set(i_map, 'AlphaData', ~isnan(inclination_variation))  % Make NaN cells transparent
set(gca, 'Color', 'k');                                 % Make background black
axis xy
colormap(gca, cmap)
cb = colorbar;
cb.Label.String = "[deg]";
limit = max(abs(inclination_variation(:)));
clim([-limit, limit])
xlabel('Initial semi-major axis [km]'); 
ylabel('Initial inclination [deg]'); 
title('Inclination variations');



%% -------------------------------------
% 7. Filtering of high frequencies
% -------------------------------------

% 
% C.F.: section 4.
%



% -------------------------------------
% 8. Real data analysis
% -------------------------------------

% Load CelesTrak CSV files
data_leo = readtable('leo_29507.csv');
data_meo = readtable('meo_08820.csv');

% Process both datasets into [6 x N] Keplerian matrices (in km, -, deg)
[time_days_leo, kep_leo] = process_celestrak_csv(data_leo, mu_E);
[time_days_meo, kep_meo] = process_celestrak_csv(data_meo, mu_E);

% Plot titles and axes labels (matching previous sections)
labels_y = {'[km]', '[-]', '[deg]', ...
            '[deg]', '[deg]', '[deg]'};
titles_p = {'Semi-major axis (a)', 'Eccentricity (e)', 'Inclination (i)', ...
            'RAAN (\Omega)', 'Argument of Pericentre (\omega)', 'Mean Anomaly (M)'};


% Plot LEO Debris (CZ-4B R/B - NORAD 29507)
plot_real_keplerian(time_days_leo, kep_leo, labels_y, titles_p, ...
    'LEO Debris (CZ-4B R/B - 29507): Evolution of orbital elements', '#005187');

figure('Name', "LEO Debris");
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, "Evolution of keplerian elements for LEO Debris (CZ-4B R/B - 29507)");

% Filter the values to extract secular evolution (section 7)
filter_width = 15; %days
kep_filter_leo = movmean(kep_leo, filter_width, 2, 'Endpoints', 'shrink');

for k = 1:6
    nexttile;
    p1 = plot(time_days_leo, kep_leo(k, :), '-', 'Color', '#005187', 'LineWidth', 0.8);
    p1.Color = [p1.Color(1:3), 0.75];
    hold on;
    
    % Add secular trend line for slow elements
    if k <= 5
        p2 = plot(time_days_leo, kep_filter_leo(k, :), '-', 'Color', '#FF6B00', 'LineWidth', 1.0);
        p2.Color = [p2.Color(1:3), 0.8];
    end
    hold off;
    
    grid on;
    xlabel('Time [days]');
    ylabel(labels_y{k});
    title(titles_p{k});
    xlim([0, max(time_days_leo)]);
end

lgd = legend([p1, p2], {'CelesTrak data', 'Secular trend'}, 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';


% Plot MEO Satellite (LAGEOS-1 - NORAD 08820)
figure('Name', "MEO Satellite");
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, "Evolution of keplerian elements for MEO Satellite (LAGEOS-1 - 08820)");

% Filter the values to extract secular evolution
filter_width = 15; %days
kep_filter_meo = movmean(kep_meo, filter_width, 2, 'Endpoints', 'shrink');

for k = 1:6
    nexttile;
    p1 = plot(time_days_meo, kep_meo(k, :), '-', 'Color', '#005187', 'LineWidth', 0.8);
    p1.Color = [p1.Color(1:3), 0.75];
    hold on;
    
    % Add secular trend line for slow elements
    if k <= 5
        p2 = plot(time_days_meo, kep_filter_meo(k, :), '-', 'Color', '#FF6B00', 'LineWidth', 1.0);
        p2.Color = [p2.Color(1:3), 0.8];
    end
    hold off;
    
    grid on;
    xlabel('Time [days]');
    ylabel(labels_y{k});
    title(titles_p{k});
    xlim([0, max(time_days_meo)]);
end

lgd = legend([p1, p2], {'CelesTrak data', 'Secular trend'}, 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';


% Show plots when all are loaded 
set(0, 'DefaultFigureVisible', 'on');
set(findobj('Type', 'figure'), 'Visible', 'on');