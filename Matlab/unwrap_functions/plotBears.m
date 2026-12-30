function fig = plotBears(d, hours, rates)
    % Hours with a bear per 1,000 hours of recording over the day, from noon to
    % noon: observed (dots) and predicted for the study's sites (mean and 90%
    % interval). rates{1} (spring) and rates{2} (autumn) are draws x hours.
    blue = [0.18 0.39 0.68]; dark = [0.23 0.23 0.23];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6 2.4], ...
        'PaperUnits', 'inches', 'PaperSize', [6 2.4], 'PaperPosition', [0 0 6 2.4]);
    names = {'Spring', 'Autumn'};
    letters = 'ab';
    [x, order] = sort(mod(hours(:) - 12, 24));
    for s = 1:2
        ax = axes('Position', [0.09 + 0.49*(s - 1), 0.20, 0.39, 0.65]);
        hold(ax, 'on');
        r = rates{s}(:, order);
        low = zeros(numel(x), 1); high = low;
        for i = 1:numel(x)
            [low(i), high(i)] = shortestInterval(r(:, i), 0.90);
        end
        patch(ax, [x; flipud(x)], [low; flipud(high)], blue, 'FaceAlpha', 0.25, ...
            'EdgeColor', 'none');
        plot(ax, x, mean(r, 1), '-', 'Color', blue, 'LineWidth', 1.5);
        use = d.spring == (s == 1);
        success = accumarray(d.hour(use) + 1, d.success(use), [24 1]);
        trials = accumarray(d.hour(use) + 1, d.trials(use), [24 1]);
        plot(ax, mod((0:23)' - 12, 24), 1000*success./trials, 'o', 'Color', dark, ...
            'MarkerFaceColor', dark, 'MarkerSize', 3);
        plot(ax, [12 12], [0 7], ':', 'Color', [0.62 0.62 0.62], 'LineWidth', 0.6);
        set(ax, 'XLim', [0 24], 'YLim', [0 7], 'XTick', 0:6:24, ...
            'XTickLabel', {'12:00', '18:00', '0:00', '6:00', '12:00'}, 'TickDir', 'out', ...
            'Box', 'off', 'LineWidth', 0.6, 'FontName', 'Arial', 'FontSize', 8);
        xlabel(ax, 'Time of day', 'FontName', 'Arial', 'FontSize', 8);
        if s == 1
            ylabel(ax, 'Hours with a bear per 1,000', 'FontName', 'Arial', 'FontSize', 8);
        end
        text(ax, 12, 7.6, names{s}, 'FontName', 'Arial', 'FontSize', 9, ...
            'HorizontalAlignment', 'center');
        text(ax, -4, 7.6, letters(s), 'FontName', 'Arial', 'FontSize', 10, 'FontWeight', 'bold');
    end
end
