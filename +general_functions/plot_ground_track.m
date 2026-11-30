function plot_ground_track(latitude, longitude, options)
% plots a single ground track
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
        mercator = imread('mercator_projection.jpg');
        hold on;
        image([-180, 180], [90, -90], mercator)
    end

    plot(longitude(1:display_filter), latitude(1:display_filter), LineStyle='none', Marker='.', Color=options.color)
    xlabel('longitude (deg)'); 
    ylabel('latitude (deg)'); 
    xlim([-180, 180]);
    ylim([-90, 90]);
    title('Ground track');
end