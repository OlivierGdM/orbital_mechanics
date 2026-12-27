function [deltaV_min, arr_best] = compute_porkchop_min_arrival(departure_window, gravity_assist_window, arrival_window, id_asteroid, body_1, body_2, mu_body_1, R_body_1, r_soi_body_1, period_trans1_homann, period_trans2_homann)
% For every (departure, gravity assist) pair, keeps only the best arrival date.
%
% INPUT (windows in mjd2000, periods in seconds, distances in km):
% R_body_1, r_soi_body_1 - min and max flyby periapsis radius
%
% OUTPUT:
% deltaV_min [KxL] - minimum total delta V over the arrival dates [km/s], NaN if impossible
% arr_best   [KxL] - index in arrival_window of that arrival date, NaN if impossible

dim_departure      = numel(departure_window);
dim_gravity_assist = numel(gravity_assist_window);
dim_arrival        = numel(arrival_window);

mu_sun = astroConstants(4);
AU     = astroConstants(2);

deltaV_min = Inf(dim_departure, dim_gravity_assist);
arr_best   = NaN(dim_departure, dim_gravity_assist);

% Cartesian ephemerides of the three bodies
[cartesian_dep, ~] = compute_asteroid_cartesian(id_asteroid, time_vector=departure_window);
[cartesian_ga, ~]  = compute_planet_cartesian(body_1, time_vector=gravity_assist_window);
[cartesian_arr, ~] = compute_planet_cartesian(body_2, time_vector=arrival_window);

% First transfer arcs
deltaV_dep_table = NaN(dim_departure, dim_gravity_assist);
VF_trans1_table  = NaN(3, dim_departure, dim_gravity_assist);

for dep = 1:dim_departure
    for ga = 1:dim_gravity_assist
        TOF = (gravity_assist_window(ga) - departure_window(dep))*24*3600;
        if TOF < period_trans1_homann*0.3 || TOF > period_trans1_homann*2.1, continue; end

        [~, P, E, ERROR, VI, VF] = lambertMR(cartesian_dep(1:3, dep), cartesian_ga(1:3, ga), TOF, mu_sun, 0, 0, 0, 0);
        if ERROR ~= 0 || P/(1+E) < 0.2*AU, continue; end

        deltaV_dep_table(dep, ga)   = norm(VI(:) - cartesian_dep(4:6, dep));
        VF_trans1_table(:, dep, ga) = VF(:);
    end
end

% Second transfer arcs
deltaV_arr_table = NaN(dim_gravity_assist, dim_arrival);
VI_trans2_table  = NaN(3, dim_gravity_assist, dim_arrival);

for ga = 1:dim_gravity_assist
    for arr = 1:dim_arrival
        TOF = (arrival_window(arr) - gravity_assist_window(ga))*24*3600;
        if TOF < period_trans2_homann*0.3 || TOF > period_trans2_homann*2.1, continue; end

        [~, P, E, ERROR, VI, VF] = lambertMR(cartesian_ga(1:3, ga), cartesian_arr(1:3, arr), TOF, mu_sun, 0, 0, 0, 0);
        if ERROR ~= 0 || P/(1+E) < 0.2*AU, continue; end

        deltaV_arr_table(ga, arr)   = norm(cartesian_arr(4:6, arr) - VF(:));
        VI_trans2_table(:, ga, arr) = VI(:);
    end
end

% Combination through the powered gravity assist
for ga = 1:dim_gravity_assist
    v_ga = cartesian_ga(4:6, ga);

    valid_departures = find(~isnan(deltaV_dep_table(:, ga)))';
    valid_arrivals   = find(~isnan(deltaV_arr_table(ga, :)));

    for dep = valid_departures
        v_min_vec = VF_trans1_table(:, dep, ga) - v_ga;
        v_min = norm(v_min_vec);

        for arr = valid_arrivals
            % The flyby cost is >= 0: skip if this arrival cannot improve the minimum
            deltaV_legs = deltaV_dep_table(dep, ga) + deltaV_arr_table(ga, arr);

            % if the combination of the two legs is already bigger than the previuos one we skip it 
            if deltaV_legs >= deltaV_min(dep, ga), continue; end

            v_sup_vec = VI_trans2_table(:, ga, arr) - v_ga;
            v_sup = norm(v_sup_vec);

            cos_delta = dot(v_min_vec, v_sup_vec) / (v_min*v_sup);
            delta_hyp = acos(max(-1, min(1, cos_delta)));

            delta_fun = @(rp) asin(1/(1 + rp*v_min^2/mu_body_1)) + asin(1/(1 + rp*v_sup^2/mu_body_1)) - delta_hyp;

            % A solution exists only if delta_fun changes sign between the two radii
            if delta_fun(R_body_1) <= 0 || delta_fun(r_soi_body_1) >= 0, continue; end
            rp = fzero(delta_fun, [R_body_1, r_soi_body_1]);

            v_pericenter_min = sqrt(mu_body_1 * (2/rp + v_min^2 / mu_body_1));
            v_pericenter_sup = sqrt(mu_body_1 * (2/rp + v_sup^2 / mu_body_1));
            deltaV_ga = abs(v_pericenter_sup - v_pericenter_min);

            deltaV_tot = deltaV_legs + deltaV_ga;

            if deltaV_tot < deltaV_min(dep, ga)
                deltaV_min(dep, ga) = deltaV_tot;
                arr_best(dep, ga)   = arr;
            end
        end
    end
end
% we evaluate equals to NaN every element which was not adequate 
deltaV_min(isinf(deltaV_min)) = NaN;
end