function plot_ground_track(latitude, longitude, options)
    % plot_ground_track - Function to plot a provided ground track 
    %
    % PROTOTYPE:
    % plot_ground_track(latitude, longitude)
    % plot_ground_track(latitude, longitude, plot_earth=true)
    % plot_ground_track(latitude, longitude, displayed_periods=1, iterations_per_period=1000, color='r')
    %
    % INPUT:
    % latitude [1xN]  - List of latitudes to be plotted [deg]
    % longitude [1xN] - List of longitudes to be plotted [deg]
    % options         - plot_ground_track options:
    %                       max_index             - integer, maximum index of latitude and longitude to plot 
    %                       displayed_periods     - integer, number of periods to plot; to be used with iterations_per_period
    %                       iterations_per_period - integer, number of iterations calculated at each period; to be used with displayed_periods
    %                       plot_earth            - logical, to display the background of the earth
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
        latitude
        longitude
        options.max_index (1, 1) double {mustBeInteger}
        options.displayed_periods (1, 1) double {mustBeInteger}
        options.iterations_per_period (1, 1) double {mustBeInteger}
        options.plot_earth (1, 1) logical = false
        options.color string = 'g'
        options.label string = 'Ground track' % Optional: useful for the legend
    end

    % Compute index filter
    if ~isfield(options, 'max_index')
        options.max_index = length(latitude);
    end
    if ~(isfield(options, 'displayed_periods') && isfield(options, 'iterations_per_period'))
        options.displayed_periods = length(latitude);
        options.iterations_per_period = 1;
    end
    display_filter = min([length(latitude), ...                                                     % Ensure display_filter is not bigger than largest available index
                          options.max_index, ...                                                    % Cut at provided max index
                          options.displayed_periods * options.iterations_per_period, ...            % Cut at provided max number of periods
                          max(1, min([find(all(isnan(latitude), 1), 1) - 1, length(latitude)])) ]); % Cut right before first NaN, or at 1 if latitude is a NaN array. If no NaN, return max index


    % Extract and filter vectors BEFORE inserting NaNs
    lat_plot = latitude(1:display_filter);
    lon_plot = longitude(1:display_filter);
    lat_plot = lat_plot(:);
    lon_plot = lon_plot(:);

    % Handle +-180 deg discontinuity using NaNs
    jump_idx = find(abs(diff(lon_plot)) > 300);
    for k = length(jump_idx):-1:1
        idx = jump_idx(k);
        lon_plot = [lon_plot(1:idx); NaN; lon_plot(idx+1:end)];
        lat_plot = [lat_plot(1:idx); NaN; lat_plot(idx+1:end)];
    end

    if options.plot_earth
        ax = gca;

        % Plot the Earth background in black and white
        if isempty(ax.UserData) || ~isfield(ax.UserData, 'earth_plotted')
            S = load('topo.mat', 'topo');
            topo_shifted = [S.topo(:, 181:360), S.topo(:, 1:180)];
            
            % Create an actual image to plot using image
            is_land = topo_shifted > 0;
            bg_rgb = ones(180, 360, 3);

            for c = 1:3
                channel = bg_rgb(:, :, c);
                channel(is_land) = 0.88;
                bg_rgb(:, :, c) = channel;
            end
            
            h_bg = image(ax, [-179.5 179.5], [-89.5 89.5], bg_rgb, 'HandleVisibility', 'off');
            set(ax, 'YDir', 'normal');
            hold(ax, 'on');
            
            % Coasts
            [~, h_coast] = contour(ax, -179.5:1:179.5, -89.5:1:89.5, topo_shifted, [0 0], ...
                'LineColor', [0.55 0.55 0.55], 'LineWidth', 0.6, 'HandleVisibility', 'off');
            
            % Display the image as the background to avoid erasing an already existing ground track
            uistack([h_bg, h_coast], 'bottom');

            axis(ax, 'equal');
            xlim(ax, [-180 180]);
            ylim(ax, [-90 90]);
            xticks(ax, -180:60:180);
            yticks(ax, -90:30:90);
            grid(ax, 'on');
            ax.Layer = 'top'; 
            box(ax, 'on');
            xlabel(ax, 'Longitude [deg]');
            ylabel(ax, 'Latitude [deg]');

            ax.UserData.earth_plotted = true;
        end
        
        hold(ax, 'on');

        % Ground track
        plot(ax, lon_plot, lat_plot, '-', 'Color', options.color, 'LineWidth', 1.4, 'DisplayName', options.label);
        plot(ax, latitude(1)*0 + longitude(1), latitude(1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', options.color, 'MarkerEdgeColor', 'k', 'DisplayName', "Start (" + options.label + ")", 'HandleVisibility', 'off');
        plot(ax, longitude(display_filter), latitude(display_filter), 's', 'MarkerSize', 7, 'MarkerFaceColor', options.color, 'MarkerEdgeColor', 'k', 'DisplayName', "End (" + options.label + ")", 'HandleVisibility', 'off');
        
        lgd = legend(ax, 'show', 'Location', 'northoutside', 'NumColumns', 3);
        lgd.Box = 'off';

    else
        plot(lon_plot, lat_plot, '-', 'Color', options.color, 'LineWidth', 1.2, 'DisplayName', options.label);
        hold on;
        xlabel('Longitude [deg]'); 
        ylabel('Latitude [deg]'); 
        title('Ground track');
    end
end

