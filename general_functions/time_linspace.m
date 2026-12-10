function time = time_linspace(propagation_time, period, iterations_per_period, unit)
    % time_linspace - Function to conveniently calculate a time linspace for simulating trajectories
    %
    % PROTOTYPE:
    % plot_ground_track(cartesians)
    % plot_ground_track(cartesians, plot_earth=true)
    % plot_ground_track(cartesians, displayed_periods=1, iterations_per_period=1000, color='r')
    %
    % INPUT:
    % propagation_time [1]  - Duration of the time segment [T]
    % period [1]                - Length of the period [T (s)]
    % iterations_per_period [1] - Number of instants per period to appear in the time segment [T^-1 (s^-1)]
    % unit                  - Id of the time unit used for propagation_time
    %                           1 - periods
    %                           2 - seconds
    %                           3 - minutes
    %                           4 - hours
    %                           5 - days
    %                           6 - months
    %                           7 - years
    %
    % OUTPUT:
    % time [1xN] - Evenly spaced instants between 0 and propagation_time
    %
    % CONTRIBUTORS:
    % Olivier GdM
    %
    % VERSIONS
    % 2026-11-30: First version
    
    arguments
        propagation_time (1, 1) double
        period (1, 1) double
        iterations_per_period (1, 1) double {mustBeInteger} = 10000
        unit (1, 1) double {mustBeInteger} = -1
    end

    if unit == 1 % propagation_time in periods
        total_time_in_seconds = propagation_time * period;
        total_time_in_periods = propagation_time;

    elseif unit == 2 % propagation_time in seconds
        total_time_in_seconds = propagation_time;
        total_time_in_periods = propagation_time / period;

    elseif unit == 3 % propagation_time in minutes
        total_time_in_seconds = propagation_time *60;
        total_time_in_periods = total_time_in_seconds / period;

    elseif unit == 4 % propagation_time in hours
        total_time_in_seconds = propagation_time *3600;
        total_time_in_periods = total_time_in_seconds / period;

    elseif unit == 5 % propagation_time in days
        total_time_in_seconds = propagation_time *24 *3600;
        total_time_in_periods = total_time_in_seconds / period;

    elseif unit == 6 % propagation_time in months
        total_time_in_seconds = propagation_time *30.4167 *24 *3600;
        total_time_in_periods = total_time_in_seconds / period;

    elseif unit == 7 % propagation_time in years
        total_time_in_seconds = propagation_time *365.25 *24 *3600;
        total_time_in_periods = total_time_in_seconds / period;

    else
        total_time_in_seconds = 0;
        total_time_in_periods = 0;
    end

    time = linspace(0, total_time_in_seconds, total_time_in_periods*iterations_per_period);
end