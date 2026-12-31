function fig = plotClassicalTests(results)
    % The nine examples of ClassicalTests.m. Dots are headings. The curve is the
    % density that the model predicts, the arc inside the ring the 90% interval of
    % the mean direction, and dashed lines the true directions. A red line is an
    % expected direction. results{i} is {headings, draws, name}, see plotRing.
    blue = [0.18 0.39 0.68]; grey = [0.54 0.54 0.54]; amber = [0.83 0.56 0];
    rows = 3; cols = 4; size = [7.2 6];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 size], ...
        'PaperUnits', 'inches', 'PaperSize', size, 'PaperPosition', [0 0 size]);
    place = 0;
    for i = 1:numel(results)
        [y, draws, name] = results{i}{:};
        if iscell(y) % two groups
            colors = {grey, amber};
            for g = 1:2
                place = place + 1;
                fit = struct('mu', draws.mu(:, g), 'kappa', draws.kappa(:, g), 'truth', draws.truth(g));
                plotRing(panel(rows, cols, place), y{g}, fit, colors{g}, sprintf('%d  %s', i, name{g}));
            end
        elseif isfield(draws, 'b1')
            place = place + 1;
            ax = panel(rows, cols, place, 0.25);
            set(ax, 'Position', get(ax, 'Position') + [0 0.045 0 -0.045]); % room for the label below
            plotSlope(ax, y(:, 1), y(:, 2), draws, blue, sprintf('%d  %s', i, name));
        else
            place = place + 1;
            plotRing(panel(rows, cols, place), y, draws, blue, sprintf('%d  %s', i, name));
        end
    end
end

function plotSlope(ax, x, y, draws, color, name)
    dark = [0.23 0.23 0.23];
    hold(ax, 'on');
    grid = linspace(-1, 1, 60)';
    middle = zeros(60, 1); low = middle; high = middle;
    for i = 1:60
        mu = unwrapCircular(draws.b0 + draws.b1*grid(i));
        middle(i) = mean(mu);
        [low(i), high(i)] = shortestInterval(mu, 0.90);
    end
    turn = unwrap(middle) - middle;
    for shift = 2*pi*(-1:1) % one copy per turn, so that the curve can cross the edge
        patch(ax, [grid; flipud(grid)], ([low + turn; flipud(high + turn)] + shift)*180/pi, color, ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
        plot(ax, grid, (middle + turn + shift)*180/pi, '-', 'Color', color, 'LineWidth', 1.5);
        plot(ax, grid, (draws.truth(1) + draws.truth(2)*grid + shift)*180/pi, '--', ...
            'Color', dark, 'LineWidth', 1);
    end
    lower = -80;
    plot(ax, x, mod(y*180/pi - lower, 360) + lower, '.', 'Color', dark, 'MarkerSize', 6);
    set(ax, 'XLim', [-1.05 1.05], 'YLim', [lower, lower + 360], 'YTick', 0:90:270, 'TickDir', 'out', ...
        'Box', 'off', 'LineWidth', 0.6, 'FontName', 'Arial', 'FontSize', 7);
    xlabel(ax, 'Predictor', 'FontName', 'Arial', 'FontSize', 7);
    ylabel(ax, 'Direction (degrees)', 'FontName', 'Arial', 'FontSize', 7);
    text(ax, 0, lower + 395, name, 'FontName', 'Arial', 'FontSize', 8, 'HorizontalAlignment', 'center');
end
