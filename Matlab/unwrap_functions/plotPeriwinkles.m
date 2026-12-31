function fig = plotPeriwinkles(distance, headings, fits, titles)
    % Headings against distance for each version of the headings (a cell
    % array), with the mean direction and its 90% interval. fits{f} holds the
    % draws b0 and b1 and the mean xMean of the predictor log(1 + distance).
    blue = [0.18 0.39 0.68]; dark = [0.23 0.23 0.23];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6 2.6], ...
        'PaperUnits', 'inches', 'PaperSize', [6 2.6], 'PaperPosition', [0 0 6 2.6]);
    x = linspace(0, 130, 100)';
    letters = 'ab';
    for f = 1:numel(headings)
        ax = axes('Position', [0.10 + 0.48*(f - 1), 0.19, 0.38, 0.66]);
        hold(ax, 'on');
        middle = zeros(100, 1); low = middle; high = middle;
        for i = 1:100
            mu = unwrapCircular(fits{f}.b0 + fits{f}.b1*(log1p(x(i)) - fits{f}.xMean));
            middle(i) = mean(mu);
            [low(i), high(i)] = shortestInterval(mu, 0.90);
        end
        % Follow the curve across +-180 degrees, and draw it once per turn, so
        % that it leaves the axis at one edge and comes back at the other
        turn = unwrap(middle) - middle;
        middle = middle + turn; low = low + turn; high = high + turn;
        for shift = 2*pi*(-2:2)
            patch(ax, [x; flipud(x)], ([low; flipud(high)] + shift)*180/pi, blue, ...
                'FaceAlpha', 0.25, 'EdgeColor', 'none');
            plot(ax, x, (middle + shift)*180/pi, '-', 'Color', blue, 'LineWidth', 1.5);
        end
        plot(ax, distance, wrapPi(headings{f})*180/pi, 'o', 'Color', dark, 'MarkerSize', 3.5);
        set(ax, 'XLim', [0 130], 'YLim', [-180 180], 'YTick', -180:90:180, 'TickDir', 'out', ...
            'Box', 'off', 'LineWidth', 0.6, 'FontName', 'Arial', 'FontSize', 8);
        xlabel(ax, 'Distance moved (cm)', 'FontName', 'Arial', 'FontSize', 8);
        if f == 1; ylabel(ax, 'Heading (degrees)', 'FontName', 'Arial', 'FontSize', 8); end
        text(ax, 65, 208, titles{f}, 'FontName', 'Arial', 'FontSize', 9, ...
            'HorizontalAlignment', 'center');
        text(ax, -28, 208, letters(f), 'FontName', 'Arial', 'FontSize', 10, 'FontWeight', 'bold');
    end
end
