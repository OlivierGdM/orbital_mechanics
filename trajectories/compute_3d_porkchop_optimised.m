function deltaV_tot = compute_3d_porkchop_optimised(departure_window, gravity_assist_window, arrival_window, id_asteroid, body_1, body_2, mu_body_1, R_body_1, period_trans1_homann, period_trans2_homann)

    dim_departure      = numel(departure_window);
    dim_gravity_assist = numel(gravity_assist_window);
    dim_arrival        = numel(arrival_window);

    mu_sun  = astroConstants(4);
    AU      = astroConstants(2);

    deltaV_tot = NaN(dim_departure, dim_gravity_assist, dim_arrival);

    % Compute cartsian ephemerides of the three bodies
    [cartesian_dep, ~] = compute_asteroid_cartesian(id_asteroid, time_vector=departure_window);
    [cartesian_ga, ~]  = compute_planet_cartesian(body_1, time_vector=gravity_assist_window);
    [cartesian_arr, ~] = compute_planet_cartesian(body_2, time_vector=arrival_window);


    % Pre-calculate first transfer arcs
    deltaV_dep_table = NaN(dim_departure, dim_gravity_assist);
    VF_trans1_table  = NaN(3, dim_departure, dim_gravity_assist);

    for dep = 1:dim_departure
        r_dep_asteroid = cartesian_dep(1:3, dep);
        v_dep_asteroid = cartesian_dep(4:6, dep);

        for ga = 1:dim_gravity_assist
            r_ga_mars = cartesian_ga(1:3, ga);

            % Filter out invalid transfers and calculate departure delta_v
            TOF = (gravity_assist_window(ga) - departure_window(dep))*24*3600;
            if TOF >= period_trans1_homann*0.3 && TOF <= period_trans1_homann*2.1

                [~, P, E, ERROR,VI_trans1, VF_trans1] = lambertMR(r_dep_asteroid, r_ga_mars, TOF, mu_sun, 0, 0, 0, 0);
                rp_trans1 = norm(P/(1+E));

                if ERROR == 0 && rp_trans1 >= 0.2*AU
                    deltaV_dep_table(dep, ga) = norm(VI_trans1(:) - v_dep_asteroid(:));
                    VF_trans1_table(:, dep, ga) = VF_trans1;
                end

            end
        end
    end


    % Pre-calculate second transfer arcs
    deltaV_arr_table = NaN(dim_gravity_assist, dim_arrival);
    VI_trans2_table  = NaN(3, dim_gravity_assist, dim_arrival);

    for ga = 1:dim_gravity_assist
        r_ga_mars = cartesian_ga(1:3, ga);

        for arr = 1:dim_arrival
            r_arr_earth = cartesian_arr(1:3, arr);
            v_arr_earth = cartesian_arr(4:6, arr);

            % Filter out invalid transfers and calculate arrival delta_v
            TOF = (arrival_window(arr) - gravity_assist_window(ga))*24*3600;

            if TOF >= period_trans2_homann*0.3 && TOF <= period_trans2_homann*2.1

                [~, P_trans2, E_trans2, ERROR, VI_trans2, VF_trans2] = lambertMR(r_ga_mars, r_arr_earth, TOF, mu_sun, 0,0,0,0);
                rp_trans2 = norm(P_trans2/(1+E_trans2));

                if ERROR == 0 && rp_trans2 >= 0.2*AU

                    deltaV_arr_table(ga, arr) = norm(v_arr_earth(:) - VF_trans2(:));
                    VI_trans2_table(:, ga, arr) = VI_trans2;
                end

            end
        end
    end


    % Check transfer arcs compatibility with powered gravity assist and save total delta_v
    for ga = 1:dim_gravity_assist
        v_ga_mars = cartesian_ga(4:6, ga);

        % Only test combination of valid transfer trajectories 
        valid_departures = find(~isnan(deltaV_dep_table(:, ga)))';
        valid_arrivals = find(~isnan(deltaV_arr_table(ga, :)));

        for dep = valid_departures
            VF_trans1 = VF_trans1_table(:, dep, ga);

            for arr = valid_arrivals
                VI_trans2 = VI_trans2_table(:, ga, arr);

                % Calculate powered gravity assist delta_v
                v_min_vec = VF_trans1(:) - v_ga_mars(:);
                v_sup_vec = VI_trans2(:) - v_ga_mars(:);
                v_min = norm(v_min_vec);
                v_sup = norm(v_sup_vec);

                delta_hyp_GPA  = acos(dot(v_min_vec, v_sup_vec) / (norm(v_sup_vec)*norm(v_min_vec)));

                % Filter out invalid gravity assists
                delta_fun = @(rp) asin(1 / (1 + rp * v_min^2 / mu_body_1)) + asin(1 / (1 + rp * v_sup^2 / mu_body_1)) - delta_hyp_GPA;
                
                if delta_fun(R_body_1) <= 0, continue; end

                rp = fzero(delta_fun, [R_body_1, 1e9]);

                v_pericenter_min = sqrt(mu_body_1 * (2/rp + v_min^2 / mu_body_1));
                v_pericenter_sup = sqrt(mu_body_1 * (2/rp + v_sup^2 / mu_body_1));
                delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);

                % Calculate total delta_v for given dates. If deemed invalid previously, it stays as NaN
                deltaV_tot(dep, ga, arr) = delta_v_pericenter + deltaV_dep_table(dep, ga) + deltaV_arr_table(ga, arr) ;
            end
        end
    end
end


