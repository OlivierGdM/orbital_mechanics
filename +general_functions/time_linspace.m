function time = time_linspace(propagation_time, period, iterations_per_period, unit)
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