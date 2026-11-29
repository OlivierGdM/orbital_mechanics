function plot_ground_track(lon_1, lat_1)

lon_1 = lon_1.*(180/pi);
lat_1 = lat_1.*(180/pi);


% PLOT 

figure('Color', 'w');
ax = geoaxes;
geobasemap(ax, 'satellite'); % Può essere 'satellite', 'streets', ecc.
hold on;


lon_plot = lon_1(:); %in questo modo metto tutti i valori in colonna 
lat_plot = lat_1(:);
jump_idx = find(abs(diff(lon_plot)) > 300);

for k = length(jump_idx):-1:1
    idx = jump_idx(k);
    lon_plot = [lon_plot(1:idx); NaN; lon_plot(idx+1:end)];
    lat_plot = [lat_plot(1:idx); NaN; lat_plot(idx+1:end)];
end



h_track = geoplot(ax, lat_plot, lon_plot, 'g-', 'LineWidth', 1, 'Marker', '.');
h_start = geoplot(ax, lat_1(1), lon_1(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'w');
h_end   = geoplot(ax, lat_1(end), lon_1(end), 'gs', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'w');


% 4. Legenda
legend([h_track, h_start, h_end,], {'Ground track', 'Start', 'End'}, 'Location', 'north');
hold off;


end 