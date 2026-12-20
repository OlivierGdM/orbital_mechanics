function plot_orbit(cartesian, time, options)
    % plot_orbit - Function to plot a provided orbital trajectory in cartesian coordinates
    %
    % PROTOTYPE:
    % plot_ground_track(cartesians)
    % plot_ground_track(cartesians, plot_earth=true)
    % plot_ground_track(cartesians, displayed_periods=1, iterations_per_period=1000, color='r')
    %
    % INPUT:
    % cartesian [6xN] - List of cartesian coordinates of the object, with each column being a coordinate vector [rx; ry; rz; vx; vy; vz], [L, L/T]
    % options         - plot_ground_track options:
    %                       max_index             - integer, maximum index of latitude and longitude to plot 
    %                       displayed_periods     - integer, number of periods to plot; to be used with iterations_per_period
    %                       iterations_per_period - integer, number of iterations calculated at each period; to be used with displayed_periods
    %                       plot_earth            - logical, to display a 1:1 representation of the earth in (0, 0)
    %                       plot_sun              - logical, to display a 10:1 representation of the sun in (0, 0)
    %                       line_style            - string, linestyle of the trajectory
    %                       color                 - string, color of the plotted ground track
    %
    % OUTPUT:
    % None
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version

    arguments
        cartesian
        time = []
        options.max_index (1, 1) double {mustBeInteger}
        options.displayed_periods (1, 1) double {mustBeInteger}
        options.iterations_per_period (1, 1) double {mustBeInteger}
        options.plot_earth (1, 1) logical = false
        options.plot_sun (1, 1) logical = false
        options.line_style string = '-'
        options.color string = ""
        options.label string = ""
        options.time_unit string {mustBeMember(options.time_unit, ["seconds", "hours", "days", "periods"])} = "days"
        options.period (1, 1) double = NaN
    end

    % Compute sample index filter
    if ~isfield(options, 'max_index')
        options.max_index = size(cartesian, 2);
    end
    if ~(isfield(options, 'displayed_periods') && isfield(options, 'iterations_per_period'))
        options.displayed_periods = size(cartesian, 2);
        options.iterations_per_period = 1;
    end
    % Create a valid display filter
    display_filter = min([size(cartesian, 2), ...                                                       % Ensure display_filter is not bigger than largest available index
                          options.max_index, ...                                                        % Cut at provided max index
                          options.displayed_periods * options.iterations_per_period, ...                % Cut at provided max number of periods
                          max(1, min([find(all(isnan(cartesian), 1), 1) - 1, size(cartesian, 2)])) ]);  % Cut right before first NaN, or at 1 if cartesian is a NaN array. If no NaN, return max index

    % Plot the Earth using truecolor RGB so the time colormap does not affect it
    if options.plot_earth
        radius_E = 6378.137;
        [X, Y, Z] = sphere(100);
        X = X * radius_E;
        Y = Y * radius_E;
        Z = Z * radius_E;

        load('topo.mat', 'topo', 'topomap1');
        n_colors = size(topomap1, 1);
        topo_norm = (topo - min(topo(:))) / (max(topo(:)) - min(topo(:)));
        topo_idx = max(1, min(n_colors, round(topo_norm * (n_colors - 1)) + 1));
        earth_rgb = reshape(topomap1(topo_idx, :), [size(topo), 3]);

        surf(X, Y, Z, earth_rgb, ...
            'FaceColor', 'texturemap', ...
            'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
        lighting none;
        hold on;
    end

    % Plot the Sun
    if options.plot_sun
        radius_S = 6.957e6; % 10x scaled for visibility
        [X, Y, Z] = sphere(100);
        X = X * radius_S;
        Y = Y * radius_S;
        Z = Z * radius_S;
        sun_texture = rand(size(Z)) * 0.3 + 0.7;
        surf(X, Y, Z, sun_texture, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        hold on;
    end

    % Extract filtered coordinates
    x = cartesian(1, 1:display_filter);
    y = cartesian(2, 1:display_filter);
    z = cartesian(3, 1:display_filter);

    if options.color ~= ""
        % Fixed-color trajectory (ideal for the stationary unperturbed reference orbit)
        plot3(x, y, z, ...
            'LineStyle', options.line_style, ...
            'Color', options.color, ...
            'LineWidth', 1.8, ...
            'DisplayName', options.label);
    else
        % Time-evolving color gradient trajectory
        if isempty(time) || length(time) < display_filter
            error('A valid time vector matching the length of cartesian must be provided.');
        end

        t_plot = reshape(time(1:display_filter), 1, []);
        switch options.time_unit
            case "hours"
                t_scaled = t_plot / 3600;
                cb_label = 'Elapsed time [hours]';
            case "days"
                t_scaled = t_plot / 86400;
                cb_label = 'Elapsed time [days]';
            case "periods"
                if isnan(options.period)
                    error('Option "period" must be specified when time_unit is "periods".');
                end
                t_scaled = t_plot / options.period;
                cb_label = 'Elapsed time [periods]';
            otherwise
                t_scaled = t_plot;
                cb_label = 'Elapsed time [s]';
        end

        surface([x; x], [y; y], [z; z], [t_scaled; t_scaled], ...
            'FaceColor', 'none', ...
            'EdgeColor', 'interp', ...
            'LineWidth', 1.4, ...
            'HandleVisibility', 'off');

        % Add an invisible line for legend of the surface plot
        cmap = turbo(256);
        if options.label ~= ""
            plot3(nan, nan, nan, '-', 'Color', cmap(180, :), 'LineWidth', 1.8, ...
                'DisplayName', options.label);
        end

        % Start and end markers
        hold on
        plot3(x(1), y(1), z(1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', cmap(1, :), 'MarkerEdgeColor', 'k', 'DisplayName', 'Start', 'HandleVisibility', 'off');
        plot3(x(end), y(end), z(end), 's', 'MarkerSize', 7, 'MarkerFaceColor', cmap(end, :), 'MarkerEdgeColor', 'k', 'DisplayName', 'End', 'HandleVisibility', 'off');
        colormap(cmap);
        cb = colorbar;
        cb.Label.String = cb_label;
        cb.Label.FontSize = 11;
    end

    view(135, 25);
    grid on;
    axis equal;
    xlabel('X [km]');
    ylabel('Y [km]');
    zlabel('Z [km]');
    title('3D Orbital Trajectory Evolution');

    if options.label ~= ""
        legend('show', 'Location', 'northoutside', 'Orientation', 'horizontal');
    end
end