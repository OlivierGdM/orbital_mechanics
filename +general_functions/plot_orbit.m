function plot_orbit(cartesian, options)

    arguments
        cartesian
        options.max_index (1, 1) double {mustBeInteger}
        options.displayed_periods (1, 1) double {mustBeInteger}
        options.iterations_per_period (1, 1) double {mustBeInteger}
        options.plot_earth (1, 1) logical = false
        options.plot_sun (1, 1) logical = false
        options.line_style string = '-'
        options.color string = 'b'
    end

    % Calculate the filter depending on options
    if ~isfield(options, 'max_index')
        options.max_index = size(cartesian, 2);
    end
    if ~(isfield(options, 'displayed_periods') && isfield(options, 'iterations_per_period'))
        options.displayed_periods = size(cartesian, 2);
        options.iterations_per_period = 1;
    end
    display_filter = min([size(cartesian, 2), options.max_index, options.displayed_periods*options.iterations_per_period]);

    % Plot the Earth
    if options.plot_earth
        radius_E = 6378.137;  
        [X, Y, Z] = sphere(100);
        X = X * radius_E;
        Y = Y * radius_E;
        Z = Z * radius_E;
        load topo;
        props.FaceColor = 'texturemap';
        props.EdgeColor = 'none';
        surf(X, Y, Z, 'CData', topo, props);
        colormap(topomap1);   
        axis equal;           
        grid on;              
        view(3);              
        lighting gouraud;     
        camlight;      
        hold on;
    end

    % Plot the Sun
    if options.plot_sun
        radius_S = 6.957e6;  % 10 times too large for visibility
        [X, Y, Z] = sphere(100);
        X = X * radius_S;
        Y = Y * radius_S;
        Z = Z * radius_S;
        sun_texture = rand(size(Z)) * 0.3 + 0.7;
        surf(X, Y, Z, sun_texture, 'EdgeColor', 'none');
        colormap(hot);   
        caxis([0 1]);
        axis equal;           
        grid on;              
        view(3);                  
        hold on;
    end

    % Plot the trajectory
    plot3(cartesian(1, 1:display_filter), cartesian(2, 1:display_filter), cartesian(3, 1:display_filter), LineStyle=options.line_style, Color=options.color);
    xlabel('X (km)'); 
    ylabel('Y (km)'); 
    zlabel('Z (km)');
    title('Two body problem orbit representation');
    axis equal;
    grid on;
end