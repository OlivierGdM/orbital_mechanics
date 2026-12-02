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
        time
        options.max_index (1, 1) double {mustBeInteger}
        options.displayed_periods (1, 1) double {mustBeInteger}
        options.iterations_per_period (1, 1) double {mustBeInteger}
        options.plot_earth (1, 1) logical = false
        options.plot_sun (1, 1) logical = false
        options.line_style string = '-'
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
    x = cartesian(1, 1:display_filter);
    y = cartesian(2, 1:display_filter);
    z = cartesian(3, 1:display_filter);
    colore_tempo = time;

    % Creazione della linea sfumata
    surface([x; x], [y; y], [z; z], [colore_tempo; colore_tempo], ...
        'FaceColor', 'none', ...
        'EdgeColor', 'interp', ...
        'LineWidth', 2);

    view(3)             % Imposta la vista 3D (surface parte in 2D)
    grid on
    colorbar            % Mostra la barra dei colori associata al tempo
    colormap(jet)       % Opzionale: sceglie la scala colori (es. parula, turbo, hot)

    xlabel('X (km)'); 
    ylabel('Y (km)'); 
    zlabel('Z (km)');
    title('Two body problem orbit representation');
    axis equal;
    grid on;
end