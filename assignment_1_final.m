%
% assignment_1_final.m - Asteroid 549083 -> powered gravity assist at Mars -> Earth
%
% Created on dec 19 2026 (merge of assignment_1.m and assignment_1_bis.m)
%
% Steps:
%   1. Hohmann estimates -> TOF band for each leg
%   2. Coarse grid (10 days) over 2030-2060 with compute_porkchop_min_arrival
%      (Lambert tables per leg and PGA combination inside the function)
%   3. Best window of each synodic cycle
%   4. Fine grid (2 days) around each window -> fmincon refinement
%   5. Results and plots (heliocentric transfer and flyby hyperbolas)
%   6. Failed PGA: pericentre altitude 30% higher, same signed impulse
%

clc; close all; clear;

addpath("./general_functions");
addpath("./om_functions");
addpath("./trajectories");
addpath("./time_conversion");

% -------------------------------------
% Simulation parameters
% -------------------------------------
id_asteroid = 549083;
id_earth = 3;
id_mars = 4;

mu_sun = astroConstants(4);   % gravitational constant of the sun [km^3/s^2]
mu_mars = astroConstants(14); % gravitational constant of mars [km^3/s^2]
AU = astroConstants(2);       % [km]
r_mars = astroConstants(24);  % radius of mars [km]

start_date = [2030, 1, 1, 0, 0, 0];
last_date = [2060, 1, 1, 0, 0, 0];
start_date_mjd2000 = date2mjd2000(start_date);
last_date_mjd2000 = date2mjd2000(last_date);

r_min = r_mars + 150;          % minimum flyby radius (150 km of altitude) [km]

%% -------------------------------------
% 1. Hohmann estimates and TOF band
% -------------------------------------
kepler_asteroid = ephAsteroids(start_date_mjd2000, id_asteroid);
kepler_mars = uplanet(start_date_mjd2000, id_mars);
kepler_earth = uplanet(start_date_mjd2000, id_earth);

period_asteroid = 2*pi*sqrt( kepler_asteroid(1)^3/mu_sun ); % Orbital period [s]
period_mars = 2*pi*sqrt( kepler_mars(1)^3/mu_sun );         % Orbital period [s]
period_earth = 2*pi*sqrt( kepler_earth(1)^3/mu_sun );       % Orbital period [s]

rp_asteroid = kepler_asteroid(1) * (1 - kepler_asteroid(2));
ra_mars = kepler_mars(1) * (1 + kepler_mars(2));
rp_earth = kepler_earth(1) * (1 - kepler_earth(2));

a_trans1_homann = (rp_asteroid + ra_mars) / 2;
period_trans1_homann = pi*sqrt( a_trans1_homann^3/mu_sun ); % [s]
a_trans2_homann = (ra_mars + rp_earth) / 2;
period_trans2_homann = pi*sqrt( a_trans2_homann^3/mu_sun ); % [s]

% synodic periods [days]
T_synodic1 = 2*pi / abs(2*pi/period_asteroid - 2*pi/period_mars) / 86400; % asteroid - mars
T_synodic2 = 2*pi / abs(2*pi/period_mars - 2*pi/period_earth) / 86400;    % mars - earth

% sphere of influence of mars: largest possible flyby radius [km]
r_soi = kepler_mars(1) * (mu_mars/mu_sun)^(2/5);

fprintf('T Hohmann leg 1 / leg 2 : %.1f / %.1f days\n', period_trans1_homann/86400, period_trans2_homann/86400);
fprintf('T synodic ast-mars / mars-earth : %.1f / %.1f days\n\n', T_synodic1, T_synodic2);

%% -------------------------------------
% 2. Coarse grid over the whole span
% -------------------------------------
% The same date grid is used for departure, flyby and arrival.
% compute_porkchop_min_arrival solves each leg once for every pair of dates
% (TOF band and perihelion > 0.2 AU), combines them through the PGA and keeps
% only the best arrival date for every (departure, flyby): the output is n x n,
% so a 10-day step is affordable.

step = 10; % [days]
mjd2000_grid = start_date_mjd2000 : step : last_date_mjd2000;
n = numel(mjd2000_grid);

tic
[deltaV_tot_dep_arr, finish_best] = compute_porkchop_min_arrival(mjd2000_grid, mjd2000_grid, mjd2000_grid, ...
                                        id_asteroid, id_mars, id_earth, mu_mars, r_min, r_soi, ...
                                        period_trans1_homann, period_trans2_homann);
fprintf('Coarse grid (%d dates, step %d days): %.1f s\n', n, step, toc);

%% -------------------------------------
% 3. Windows: best solution of each synodic cycle
% -------------------------------------
% Best deltaV for each departure date; every local minimum of this curve
% (at least half a synodic period apart) is a launch window.
[deltaV_dep, arr_best] = min(deltaV_tot_dep_arr, [], 2);

deltaV_dep_filled = deltaV_dep;
deltaV_dep_filled(isnan(deltaV_dep)) = max(deltaV_dep);
min_separation = round(0.5 * min(T_synodic1, T_synodic2) / step);
idx_windows = find(islocalmin(deltaV_dep_filled, 'MinSeparation', min_separation) & ~isnan(deltaV_dep));

[~, order] = sort(deltaV_dep(idx_windows));
n_windows = min(5, numel(idx_windows));
idx_windows = idx_windows(order(1:n_windows));

dates_windows = NaN(n_windows, 3);
for w = 1:n_windows
    dep = idx_windows(w);
    arr = arr_best(dep);
    dates_windows(w,:) = mjd2000_grid([dep, arr, finish_best(dep,arr)]);
end

%% -------------------------------------
% 4. Refinement: fine grid, then fmincon (one run per window)
% -------------------------------------
% The fine grid (+-30 days, step 2 days) gives fmincon a better starting point:
% fmincon is a local method and can stop early, e.g. next to the TOF limits.
shift_fine = -30 : 2 : 30; % [days]

% fmincon works on the shift y = x - x0 [days] (|y| <= 30): with the dates
% themselves (~16000 mjd2000) the finite-difference steps are badly scaled
options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off');

cost = @(x) costFun(x, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU, ...
                    period_trans1_homann, period_trans2_homann, r_min, r_soi);

x_opt_windows = NaN(n_windows, 3);
deltaV_opt_windows = NaN(n_windows, 1);
deltaV_fine_windows = NaN(n_windows, 1);

fprintf('\n--- WINDOWS ---\n');
fprintf('%2s  %-10s %-10s %-10s %10s %10s %10s\n', '#', 'Departure', 'Flyby', 'Arrival', 'dV grid', 'dV fine', 'dV fmincon');
for w = 1:n_windows
    dep_fine = dates_windows(w,1) + shift_fine;
    arr_fine = dates_windows(w,2) + shift_fine;
    finish_fine = dates_windows(w,3) + shift_fine;
    [deltaV_fine, finish_fine_best] = compute_porkchop_min_arrival(dep_fine, arr_fine, finish_fine, ...
                                          id_asteroid, id_mars, id_earth, mu_mars, r_min, r_soi, ...
                                          period_trans1_homann, period_trans2_homann);

    [deltaV_fine_windows(w), k] = min(deltaV_fine(:), [], 'omitnan');
    [i_dep, i_arr] = ind2sub(size(deltaV_fine), k);
    x0 = [dep_fine(i_dep), arr_fine(i_arr), finish_fine(finish_fine_best(i_dep, i_arr))];

    [y_opt, deltaV_opt_windows(w)] = fmincon(@(y) cost(x0 + y), [0 0 0], [], [], [], [], -30*[1 1 1], 30*[1 1 1], [], options);
    x_opt_windows(w,:) = x0 + y_opt;

    d1 = mjd20002date(x0(1)); d2 = mjd20002date(x0(2)); d3 = mjd20002date(x0(3));
    fprintf('%2d  %04d-%02d-%02d %04d-%02d-%02d %04d-%02d-%02d %10.4f %10.4f %10.4f\n', w, ...
        d1(1:3), d2(1:3), d3(1:3), deltaV_dep(idx_windows(w)), deltaV_fine_windows(w), deltaV_opt_windows(w));
end

[deltaV_opt, best] = min(deltaV_opt_windows);
x_opt = x_opt_windows(best,:);

%% -------------------------------------
% 5. Results
% -------------------------------------
[dv_opt, details] = costFun(x_opt, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU, ...
                            period_trans1_homann, period_trans2_homann, r_min, r_soi);

date_dep_opt  = mjd20002date(x_opt(1));
date_arr1_opt = mjd20002date(x_opt(2));
date_arr2_opt = mjd20002date(x_opt(3));
TOF_opt1 = x_opt(2) - x_opt(1); % [days]
TOF_opt2 = x_opt(3) - x_opt(2); % [days]

% flyby hyperbolas
v_min = norm(details.v_inf_in);
v_sup = norm(details.v_inf_out);
e_min = 1 + details.rp * v_min^2 / mu_mars;
e_sup = 1 + details.rp * v_sup^2 / mu_mars;
delta_max = asin(1/(1 + r_min*v_min^2/mu_mars)) + asin(1/(1 + r_min*v_sup^2/mu_mars));

% flyby duration inside the sphere of influence
[time_soi_min, theta_soi_min] = hyperbola_soi(details.rp, e_min, r_soi, mu_mars);
[time_soi_sup, theta_soi_sup] = hyperbola_soi(details.rp, e_sup, r_soi, mu_mars);

% total velocity change given by the flyby
deltaV_flyby = norm(details.v_inf_out - details.v_inf_in);

% states of the bodies at departure, flyby and arrival (columns 1, 2, 3)
asteroid_events = compute_asteroid_cartesian(id_asteroid, time_vector=x_opt);
mars_events = compute_planet_cartesian(id_mars, time_vector=x_opt);
earth_events = compute_planet_cartesian(id_earth, time_vector=x_opt);

% heliocentric transfer arcs and their keplerian elements (first and last point)
cartesian_trans1 = transfer_arc(asteroid_events(1:3,1), details.VI_trans1, TOF_opt1*86400, mu_sun);
cartesian_trans2 = transfer_arc(mars_events(1:3,2), details.VI_trans2, TOF_opt2*86400, mu_sun);
kepler_trans1 = cartesian2kepler(cartesian_trans1(:,[1 end]), mu_sun);
kepler_trans2 = cartesian2kepler(cartesian_trans2(:,[1 end]), mu_sun);

% heliocentric speed before and after the flyby
V_before = norm(mars_events(4:6,2) + details.v_inf_in);
V_after = norm(mars_events(4:6,2) + details.v_inf_out);

fprintf('\n--- OPTIMAL SOLUTION ---\n');
fprintf('Departure asteroid : %04d-%02d-%02d %02d:%02d:%02.0f\n', date_dep_opt);
fprintf('Flyby Mars         : %04d-%02d-%02d %02d:%02d:%02.0f\n', date_arr1_opt);
fprintf('Arrival Earth      : %04d-%02d-%02d %02d:%02d:%02.0f\n', date_arr2_opt);
fprintf('ToF1 / ToF2 / Tot  : %.3f / %.3f / %.3f days\n', TOF_opt1, TOF_opt2, TOF_opt1 + TOF_opt2);

fprintf('\n--- TRANSFER ARCS ---\n');
fprintf('                         leg 1      leg 2\n');
fprintf('a [AU]            : %10.4f %10.4f\n', kepler_trans1(1,1)/AU, kepler_trans2(1,1)/AU);
fprintf('e [-]             : %10.4f %10.4f\n', kepler_trans1(2,1), kepler_trans2(2,1));
fprintf('i [deg]           : %10.4f %10.4f\n', rad2deg(kepler_trans1(3,1)), rad2deg(kepler_trans2(3,1)));
fprintf('RAAN [deg]        : %10.4f %10.4f\n', rad2deg(kepler_trans1(4,1)), rad2deg(kepler_trans2(4,1)));
fprintf('omega [deg]       : %10.4f %10.4f\n', rad2deg(kepler_trans1(5,1)), rad2deg(kepler_trans2(5,1)));
fprintf('theta start [deg] : %10.4f %10.4f\n', rad2deg(kepler_trans1(6,1)), rad2deg(kepler_trans2(6,1)));
fprintf('theta end [deg]   : %10.4f %10.4f\n', rad2deg(kepler_trans1(6,2)), rad2deg(kepler_trans2(6,2)));
fprintf('r_p [AU]          : %10.4f %10.4f\n', kepler_trans1(1,1)*(1-kepler_trans1(2,1))/AU, kepler_trans2(1,1)*(1-kepler_trans2(2,1))/AU);
fprintf('r_a [AU]          : %10.4f %10.4f\n', kepler_trans1(1,1)*(1+kepler_trans1(2,1))/AU, kepler_trans2(1,1)*(1+kepler_trans2(2,1))/AU);

fprintf('\n--- MISSION COST ---\n');
fprintf('dV_dep             : %.5f km/s\n', details.dV_dep);
fprintf('dV_GA (pericentre) : %.5f km/s (%.2e km/s)\n', details.dV_ga, details.dV_ga);
fprintf('dV_arr             : %.5f km/s\n', details.dV_arr);
fprintf('dV_tot             : %.5f km/s\n', dv_opt);

fprintf('\n--- POWERED GRAVITY ASSIST ---\n');
fprintf('v_inf- / v_inf+    : %.5f / %.5f km/s\n', v_min, v_sup);
fprintf('delta              : %.4f deg (max at 150 km: %.4f deg)\n', details.delta_deg, rad2deg(delta_max));
fprintf('rp / hp            : %.3f / %.3f km\n', details.rp, details.hp);
fprintf('e- / e+            : %.5f / %.5f\n', e_min, e_sup);
fprintf('r_SOI              : %.0f km\n', r_soi);
fprintf('Time in the SOI    : %.3f + %.3f = %.3f h (%.3f days)\n', time_soi_min/3600, time_soi_sup/3600, ...
    (time_soi_min + time_soi_sup)/3600, (time_soi_min + time_soi_sup)/86400);
fprintf('dV_flyby           : %.5f km/s, dV_GA : %.2e km/s (%.4f %% of dV_flyby)\n', deltaV_flyby, details.dV_ga, 100*details.dV_ga/deltaV_flyby);
fprintf('Heliocentric speed : %.5f -> %.5f km/s\n', V_before, V_after);

%% -------------------------------------
% Plots
% -------------------------------------
to_year = @(t) 2000 + t/365.25;

% best deltaV for each departure date
figure(1)
plot(to_year(mjd2000_grid), deltaV_dep, 'k-', 'LineWidth', 1.2, 'DisplayName', 'min \DeltaV per departure date')
hold on
plot(to_year(dates_windows(:,1)), deltaV_dep(idx_windows), 'bo', 'MarkerFaceColor', 'b', 'DisplayName', 'Windows')
plot(to_year(x_opt(1)), deltaV_opt, 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r', 'DisplayName', 'Optimum')
ylim([deltaV_opt - 0.5, deltaV_opt + 15]); grid on
xlabel('Departure date [year]'); ylabel('\DeltaV_{tot} [km/s]');
title('Best \DeltaV_{tot} for each departure date'); legend('Location', 'best');

% porkchop: departure vs flyby date (min over arrival date)
figure(2)
contourf(to_year(mjd2000_grid), to_year(mjd2000_grid), deltaV_tot_dep_arr', deltaV_opt : 0.5 : deltaV_opt + 10, 'LineStyle', 'none')
hold on
plot(to_year(x_opt(1)), to_year(x_opt(2)), 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r')
cb = colorbar; cb.Label.String = '\DeltaV_{tot} [km/s]';
xlabel('Departure date [year]'); ylabel('Flyby date [year]'); grid on
title('\DeltaV_{tot} vs departure and flyby dates');

% heliocentric trajectory
[cartesian_asteroid_opt, time_asteroid] = compute_asteroid_cartesian(id_asteroid, mjd2000=x_opt(1));
[cartesian_mars_opt, time_mars] = compute_planet_cartesian(id_mars, mjd2000=x_opt(2));
[cartesian_earth_opt, time_earth] = compute_planet_cartesian(id_earth, mjd2000=x_opt(3));


figure(3)
plot_orbit(cartesian_asteroid_opt, time_asteroid, plot_sun=true, color="#808080", line_style="--", label="Asteroid 549083")
hold on
plot_orbit(cartesian_mars_opt, time_mars, color="#D95319", line_style="--", label="Mars")
plot_orbit(cartesian_earth_opt, time_earth, color="#0072BD", line_style="--", label="Earth")
plot_orbit(cartesian_trans1, [], color="m", label="Leg 1: asteroid -> Mars")
plot_orbit(cartesian_trans2, [], color="g", label="Leg 2: Mars -> Earth")
% positions of the three bodies: circle = departure, square = flyby, triangle = arrival
markers = ["o", "s", "^"];
events = ["Departure", "Flyby", "Arrival"];
for k = 1:3
    plot3(asteroid_events(1,k), asteroid_events(2,k), asteroid_events(3,k), markers(k), 'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', '#808080', 'HandleVisibility', 'off')
    plot3(mars_events(1,k), mars_events(2,k), mars_events(3,k), markers(k), 'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', '#D95319', 'HandleVisibility', 'off')
    plot3(earth_events(1,k), earth_events(2,k), earth_events(3,k), markers(k), 'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', '#0072BD', 'HandleVisibility', 'off')
    plot3(NaN, NaN, NaN, 'k' + markers(k), 'MarkerSize', 9, 'DisplayName', events(k) + " (position of the bodies)")
end
view(2)
legend('Location', 'eastoutside', 'Orientation', 'vertical');
title(sprintf('Optimal transfer: \\DeltaV_{tot} = %.3f km/s', dv_opt));

% flyby hyperbolas in their plane: Mars in the origin, x towards the pericentre,
% y along the velocity at the pericentre. Distances in Mars radii.
theta_min = linspace(-theta_soi_min, 0, 5000);
theta_sup = linspace(0, theta_soi_sup, 5000);
r_hyp_min = details.rp*(1 + e_min) ./ (1 + e_min*cos(theta_min)) / r_mars;
r_hyp_sup = details.rp*(1 + e_sup) ./ (1 + e_sup*cos(theta_sup)) / r_mars;

% asymptotes: they cross the x axis at the centre of the hyperbola, |a|*e
centre_min = e_min * mu_mars/v_min^2 / r_mars;
centre_sup = e_sup * mu_mars/v_sup^2 / r_mars;
s = [0, 2*r_soi/r_mars];
asymptote_min = [centre_min - s/e_min; -s*sqrt(1 - 1/e_min^2)];
asymptote_sup = [centre_sup - s/e_sup;  s*sqrt(1 - 1/e_sup^2)];

figure(4)
circle = linspace(0, 2*pi, 400);
limits = [1.05*r_soi/r_mars, 8]; % whole sphere of influence, close-up
names = ["Whole sphere of influence", sprintf("Close-up: h_p = %.1f km, \\delta = %.2f deg", details.hp, details.delta_deg)];
tiledlayout(1, 2, 'TileSpacing', 'compact')
for k = 1:2
    nexttile
    fill(cos(circle), sin(circle), [0.85 0.33 0.10], 'DisplayName', 'Mars')
    hold on
    plot(r_soi/r_mars*cos(circle), r_soi/r_mars*sin(circle), 'k:', 'DisplayName', 'Sphere of influence')
    plot(asymptote_min(1,:), asymptote_min(2,:), 'm--', 'DisplayName', 'Incoming asymptote')
    plot(asymptote_sup(1,:), asymptote_sup(2,:), 'g--', 'DisplayName', 'Outgoing asymptote')
    plot(r_hyp_min.*cos(theta_min), r_hyp_min.*sin(theta_min), 'm-', 'LineWidth', 1.8, 'DisplayName', 'Incoming hyperbola')
    plot(r_hyp_sup.*cos(theta_sup), r_hyp_sup.*sin(theta_sup), 'g-', 'LineWidth', 1.8, 'DisplayName', 'Outgoing hyperbola')
    plot(details.rp/r_mars, 0, 'kp', 'MarkerSize', 11, 'MarkerFaceColor', 'y', 'DisplayName', 'Pericentre (\DeltaV_{GA})')
    axis equal; grid on
    xlim(limits(k)*[-1 1]); ylim(limits(k)*[-1 1]);
    xlabel('x [R_{Mars}]'); ylabel('y [R_{Mars}]'); title(names(k));
end
lgd = legend('Orientation', 'horizontal', 'NumColumns', 4);
lgd.Layout.Tile = 'south';

%% -------------------------------------
% 6. Failed PGA
% -------------------------------------
% The spacecraft reaches the pericentre at an altitude 30% higher than the nominal
% one and applies the same signed tangential impulse. Same incoming v_inf, same
% flyby plane and side of passage, nominal flyby epoch and second-leg TOF.
failed_rp = (details.hp * 1.3) + r_mars;
v_min = norm(details.v_inf_in);
u_vec = cross(details.v_inf_in, details.v_inf_out) / norm(cross(details.v_inf_in, details.v_inf_out));
dV_GA = details.v_pericenter_sup - details.v_pericenter_min;   % signed impulse

v_pericenter_min = sqrt(mu_mars * (2/failed_rp + v_min^2 / mu_mars));
v_pericenter_sup = v_pericenter_min + dV_GA;

v_sup = sqrt(mu_mars * (-2/failed_rp + v_pericenter_sup^2 / mu_mars));

delta_hyp_GPA = asin(1 / (1 + failed_rp * v_min^2 / mu_mars)) + asin(1 / (1 + failed_rp * v_sup^2 / mu_mars));

% rotation of the incoming direction by delta around u_vec (Rodrigues formula)
dir_in = details.v_inf_in / norm(details.v_inf_in);
dir_out = dir_in * cos(delta_hyp_GPA) + cross(u_vec, dir_in)*sin(delta_hyp_GPA) + u_vec*dot(u_vec, dir_in)*(1-cos(delta_hyp_GPA));
v_inf_out_failedGA = v_sup * dir_out;

[kep_failedGA_mars,~] = uplanet(x_opt(2), id_mars);
[kep_failedGA_earth,~] = uplanet(x_opt(3), id_earth);

cartesian_failedGA_mars = kepler2cartesian(kep_failedGA_mars', mu_sun);
cartesian_failedGA_earth = kepler2cartesian(kep_failedGA_earth', mu_sun);
cartesian_0 = [cartesian_failedGA_mars(1:3); v_inf_out_failedGA + cartesian_failedGA_mars(4:6)];
time = linspace(0, TOF_opt2*24*3600, 10000);
cartesian_failedGA_satellite = compute_cartesian(cartesian_0, time, mu_sun);
distance_earth_satellite = norm(cartesian_failedGA_earth(1:3) - cartesian_failedGA_satellite(1:3, end));

% resulting heliocentric arc compared with the nominal second leg
kepler_failed = cartesian2kepler(cartesian_failedGA_satellite(:,[1 end]), mu_sun);
angle_v_inf = acosd(min(1, dot(v_inf_out_failedGA, details.v_inf_out) / (norm(v_inf_out_failedGA)*norm(details.v_inf_out))));

fprintf('\n--- FAILED PGA (h_p x 1.3) ---\n');
fprintf('h_p nominal / failed   : %.3f / %.3f km\n', details.hp, failed_rp - r_mars);
fprintf('Signed dV_GA           : %.3e km/s\n', dV_GA);
fprintf('delta nominal / failed : %.4f / %.4f deg\n', details.delta_deg, rad2deg(delta_hyp_GPA));
fprintf('v_inf+ nominal / failed: [%.5f %.5f %.5f] / [%.5f %.5f %.5f] km/s\n', details.v_inf_out, v_inf_out_failedGA);
fprintf('|v_inf+| failed        : %.5f km/s, rotated by %.4f deg w.r.t. the nominal one\n', norm(v_inf_out_failedGA), angle_v_inf);
fprintf('                          nominal leg 2    failed arc\n');
fprintf('a [AU]                 : %12.5f %12.5f\n', kepler_trans2(1,1)/AU, kepler_failed(1,1)/AU);
fprintf('e [-]                  : %12.5f %12.5f\n', kepler_trans2(2,1), kepler_failed(2,1));
fprintf('i [deg]                : %12.5f %12.5f\n', rad2deg(kepler_trans2(3,1)), rad2deg(kepler_failed(3,1)));
fprintf('RAAN [deg]             : %12.5f %12.5f\n', rad2deg(kepler_trans2(4,1)), rad2deg(kepler_failed(4,1)));
fprintf('omega [deg]            : %12.5f %12.5f\n', rad2deg(kepler_trans2(5,1)), rad2deg(kepler_failed(5,1)));
fprintf('theta start / end [deg]: %5.2f / %5.2f  %5.2f / %5.2f\n', rad2deg(kepler_trans2(6,:)), rad2deg(kepler_failed(6,:)));
fprintf('Distance from Earth at nominal arrival: %.0f km (%.4f AU)\n', distance_earth_satellite, distance_earth_satellite/AU);

% plot: nominal second leg vs failed arc
figure(5)
plot3(cartesian_earth_opt(1,:)/AU, cartesian_earth_opt(2,:)/AU, cartesian_earth_opt(3,:)/AU, '--', 'Color', '#0072BD', 'DisplayName', 'Earth orbit')
hold on
plot3(cartesian_mars_opt(1,:)/AU, cartesian_mars_opt(2,:)/AU, cartesian_mars_opt(3,:)/AU, '--', 'Color', '#D95319', 'DisplayName', 'Mars orbit')
plot3(cartesian_trans2(1,:)/AU, cartesian_trans2(2,:)/AU, cartesian_trans2(3,:)/AU, 'g-', 'LineWidth', 1.8, 'DisplayName', 'Nominal leg 2')
plot3(cartesian_failedGA_satellite(1,:)/AU, cartesian_failedGA_satellite(2,:)/AU, cartesian_failedGA_satellite(3,:)/AU, 'r-', 'LineWidth', 1.8, 'DisplayName', 'Arc after the failed PGA')
plot3(cartesian_failedGA_mars(1)/AU, cartesian_failedGA_mars(2)/AU, cartesian_failedGA_mars(3)/AU, 's', 'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', '#D95319', 'DisplayName', 'Mars at flyby')
plot3(cartesian_failedGA_earth(1)/AU, cartesian_failedGA_earth(2)/AU, cartesian_failedGA_earth(3)/AU, '^', 'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', '#0072BD', 'DisplayName', 'Earth at nominal arrival')
plot3(cartesian_failedGA_satellite(1,end)/AU, cartesian_failedGA_satellite(2,end)/AU, cartesian_failedGA_satellite(3,end)/AU, 'rv', 'MarkerSize', 9, 'MarkerFaceColor', 'r', 'DisplayName', 'Spacecraft at nominal arrival')
plot3(0, 0, 0, 'yo', 'MarkerSize', 12, 'MarkerFaceColor', 'y', 'DisplayName', 'Sun')
axis equal; grid on; view(2)
xlabel('x [AU]'); ylabel('y [AU]'); zlabel('z [AU]');
title(sprintf('Failed PGA (h_p = %.1f km): distance from Earth at arrival = %.3f AU', failed_rp - r_mars, distance_earth_satellite/AU));
legend('Location', 'eastoutside');


%% local functions

function [dv, details] = costFun(x, id_asteroid, id_mars, id_earth, mu_sun, mu_mars, AU, period_trans1_homann, period_trans2_homann, r_min, r_max)
    % Total deltaV [km/s] for x = [departure, flyby, arrival] in mjd2000.
    % Returns 1e3 when the transfer is not acceptable.

    details = struct();
    dv = 1e3;

    [kep_dep, ~, ~] = ephAsteroids(x(1), id_asteroid);
    cartesian_dep = kepler2cartesian(kep_dep', mu_sun);
    [kep_mars, ~] = uplanet(x(2), id_mars);
    cartesian_mars = kepler2cartesian(kep_mars', mu_sun);
    [kep_earth, ~] = uplanet(x(3), id_earth);
    cartesian_earth = kepler2cartesian(kep_earth', mu_sun);

    TOF1 = (x(2) - x(1)) * 86400; % [s]
    TOF2 = (x(3) - x(2)) * 86400; % [s]
    if TOF1 < period_trans1_homann*0.3 || TOF1 > period_trans1_homann*2.1 || ...
       TOF2 < period_trans2_homann*0.3 || TOF2 > period_trans2_homann*2.1
        return;
    end

    [~, P1, E1, ERROR1, VI_trans1, VF_trans1] = lambertMR(cartesian_dep(1:3), cartesian_mars(1:3), TOF1, mu_sun, 0,0,0,0);
    [~, P2, E2, ERROR2, VI_trans2, VF_trans2] = lambertMR(cartesian_mars(1:3), cartesian_earth(1:3), TOF2, mu_sun, 0,0,0,0);
    if ERROR1 ~= 0 || ERROR2 ~= 0 || P1/(1+E1) < 0.2*AU || P2/(1+E2) < 0.2*AU
        return;
    end

    deltaV_dep_trans1 = norm(VI_trans1(:) - cartesian_dep(4:6));
    deltaV_arr_trans2 = norm(cartesian_earth(4:6) - VF_trans2(:));

    v_min_vec = VF_trans1(:) - cartesian_mars(4:6);
    v_sup_vec = VI_trans2(:) - cartesian_mars(4:6);
    v_min = norm(v_min_vec);
    v_sup = norm(v_sup_vec);
    delta_hyp_GPA = acos(min(1, dot(v_min_vec, v_sup_vec) / (v_min*v_sup)));

    delta_fun = @(rp) asin(1 / (1 + rp*v_min^2/mu_mars)) + ...
                      asin(1 / (1 + rp*v_sup^2/mu_mars)) - delta_hyp_GPA;
    if delta_fun(r_min) <= 0 || delta_fun(r_max) >= 0
        return;
    end
    rp = fzero(delta_fun, [r_min, r_max]);

    v_pericenter_min = sqrt(v_min^2 + 2*mu_mars/rp);
    v_pericenter_sup = sqrt(v_sup^2 + 2*mu_mars/rp);
    delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);

    dv = deltaV_dep_trans1 + delta_v_pericenter + deltaV_arr_trans2;

    details.rp        = rp;
    details.hp        = rp - astroConstants(24);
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


function [time_soi, theta_soi] = hyperbola_soi(rp, e, r_soi, mu)
    % Time [s] and true anomaly [rad] between the pericentre and the border of the
    % sphere of influence, for one branch of the hyperbola
    a = rp / (1 - e);                                % < 0 for a hyperbola
    theta_soi = acos((rp*(1 + e)/r_soi - 1) / e);
    F = acosh((1 - r_soi/a) / e);                    % hyperbolic anomaly
    time_soi = sqrt(-a^3/mu) * (e*sinh(F) - F);
end


function cartesian_arc = transfer_arc(r0, v0, TOF, mu)
    % Points of the transfer arc, propagated with the two-body problem
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-6);
    [~, Y] = ode113(@(t, y) [y(4:6); -mu*y(1:3)/norm(y(1:3))^3], linspace(0, TOF, 500), [r0(:); v0(:)], ode_options);
    cartesian_arc = Y';
end
