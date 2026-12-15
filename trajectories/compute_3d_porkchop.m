function deltaV_tot = compute_3d_porkchop(departure_window, gravity_assist_window, arrival_window, id_asteroid, body_1, body_2)

    dim_departure      = numel(departure_window);
    dim_gravity_assist = numel(gravity_assist_window);
    dim_arrival        = numel(arrival_window);

    mu_sun  = astroConstants(4);
    mu_mars = astroConstants(14);
    AU      = astroConstants(2);

    deltaV_tot = NaN(dim_departure, dim_gravity_assist, dim_arrival);

    for dep = 1:dim_departure

        [kep_dep, ~] = ephAsteroids(departure_window(dep), id_asteroid);

        cartesian_dep = kepler2cartesian(kep_dep', mu_sun);
        r_dep_asteroid = cartesian_dep(1:3);
        v_dep_asteroid = cartesian_dep(4:6);


        for ga = 1:dim_gravity_assist

            [kep_ga, ~] = uplanet(gravity_assist_window(ga), body_1);

            cartesian_ga = kepler2cartesian(kep_ga', mu_sun);
            r_ga_mars = cartesian_ga(1:3);
            v_ga_mars = cartesian_ga(4:6);

            TOF = (gravity_assist_window(ga) - departure_window(dep))*24*3600;
            if TOF<=0
                continue;
            end

            [~, P, E, ERROR,VI_trans1, VF_trans1] = lambertMR(r_dep_asteroid, r_ga_mars, TOF, mu_sun, 0,0,0,0);
            if ERROR ~= 0, continue; end

            rp_trans1 = norm(P/(1+E));
            if rp_trans1 < 0.2*AU
                continue;
            end

            deltaV_dep_trans1 = norm(VI_trans1(:) - v_dep_asteroid(:));


            for arr = 1:dim_arrival
                [kep_arr, mu_sun] = uplanet(arrival_window(arr), body_2);

                cartesian_arr = kepler2cartesian(kep_arr', mu_sun);
                r_arr_earth = cartesian_arr(1:3);
                v_arr_earth = cartesian_arr(4:6);

                TOF = (arrival_window(arr) - gravity_assist_window(ga))*24*3600;
                if TOF <= 0
                    continue;
                end

                [~, P_trans2, E_trans2, ERROR, VI_trans2, VF_trans2] = lambertMR(r_ga_mars, r_arr_earth, TOF, mu_sun, 0,0,0,0);
                if ERROR ~= 0, continue; end

                rp_trans2 = norm(P_trans2/(1+E_trans2));
                if rp_trans2 < 0.2*AU
                    continue;
                end

                deltaV_arr_trans2 = norm(v_arr_earth(:) - VF_trans2(:));

                v_min_vec = VF_trans1(:) - v_ga_mars(:);
                v_sup_vec = VI_trans2(:) - v_ga_mars(:);
                v_min = norm(v_min_vec);
                v_sup = norm(v_sup_vec);

                delta_hyp_GPA  = acos(dot(v_min_vec, v_sup_vec) / (norm(v_sup_vec)*norm(v_min_vec)));


                r_min = astroConstants(24) + 150; 

                
                delta_fun = @(rp) asin(1 / (1 + rp * v_min^2 / mu_mars)) + asin(1 / (1 + rp * v_sup^2 / mu_mars)) - delta_hyp_GPA;
                
                if delta_fun(r_min) <= 0
                    continue;
                end

                rp = fzero(delta_fun, [r_min, 1e9]);

                v_pericenter_min = sqrt(mu_mars * (2/rp + v_min^2 / mu_mars));
                v_pericenter_sup = sqrt(mu_mars * (2/rp + v_sup^2 / mu_mars));
                delta_v_pericenter = abs(v_pericenter_sup - v_pericenter_min);

                deltaV_tot(dep, ga, arr) = delta_v_pericenter + deltaV_dep_trans1 + deltaV_arr_trans2 ;

            end
        end
    end
end