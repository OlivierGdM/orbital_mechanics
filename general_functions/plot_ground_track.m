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

    % Axes management: create geoaxes only if it does not already exist in the figure
    if options.plot_earth
        ax = findobj(gcf, 'Type', 'geoaxes');
        if isempty(ax)
            % Delete automatic cartesian axis
            delete(gca); 
            ax = geoaxes;
            geobasemap(ax, 'satellite');
        else
            % If multiple exists, take first one
            ax = ax(1); 
        end
        hold(ax, 'on');

        % Plot ground track and markers using options.color
        geoplot(ax, lat_plot, lon_plot, '-', 'Color', options.color, 'LineWidth', 1.2, 'DisplayName', options.label);
        geoplot(ax, latitude(1), longitude(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', options.color, 'MarkerEdgeColor', 'w', 'DisplayName', "Start (" + options.label + ")");
        geoplot(ax, latitude(display_filter), longitude(display_filter), 's', 'MarkerSize', 8, 'MarkerFaceColor', options.color, 'MarkerEdgeColor', 'w', 'DisplayName', "End (" + options.label + ")");

        legend(ax, 'show', 'Location', 'northoutside', 'Orientation', 'horizontal');
    else
        plot(lon_plot, lat_plot, '-', 'Color', options.color, 'LineWidth', 1.2, 'DisplayName', options.label);
        hold on;
        xlabel('Longitude [deg]'); 
        ylabel('Latitude [deg]'); 
        title('Ground track');
    end
end

