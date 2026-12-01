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
    end

    % Calculate the filter depending on options
    if ~isfield(options, 'max_index')
        options.max_index = size(latitude, 2);
    end
    if ~(isfield(options, 'displayed_periods') && isfield(options, 'iterations_per_period'))
        options.displayed_periods = size(latitude, 2);
        options.iterations_per_period = 1;
    end
    display_filter = min([size(latitude, 2), options.max_index, options.displayed_periods*options.iterations_per_period]);

    % Plot the earth background
    if options.plot_earth
        % mercator = imread('mercator_projection.jpg');
        % hold on;
        % image([-180, 180], [90, -90], mercator)
        
        ax = geoaxes;
        geobasemap(ax, 'satellite'); % Può essere 'satellite', 'streets', ecc.
        hold on; 


        lon_plot = longitude(:); % in questo modo metto tutti i valori in colonna 
        lat_plot = latitude(:);
        jump_idx = find(abs(diff(lon_plot)) > 300);

        for k = length(jump_idx):-1:1
            idx = jump_idx(k);
            lon_plot = [lon_plot(1:idx); NaN; lon_plot(idx+1:end)];
            lat_plot = [lat_plot(1:idx); NaN; lat_plot(idx+1:end)];
        end



        h_track = geoplot(ax, lat_plot(1:display_filter), lon_plot(1:display_filter), 'g-', 'LineWidth', 1, 'Marker', '.');
        h_start = geoplot(ax, latitude(1), longitude(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', options.color, 'MarkerEdgeColor', 'w');
        h_end   = geoplot(ax, latitude(end), longitude(end), 'gs', 'MarkerSize', 8, 'MarkerFaceColor', options.color, 'MarkerEdgeColor', 'w');

        
        % 4. Legenda
        legend([h_track, h_start, h_end,], {'Ground track', 'Start', 'End'}, 'Location', 'north');
        
    end

    % plot(longitude(1:display_filter), latitude(1:display_filter), LineStyle='none', Marker='.', Color=options.color)
    % xlabel('longitude (deg)'); 
    % ylabel('latitude (deg)'); 
    % title('Ground track');
end

