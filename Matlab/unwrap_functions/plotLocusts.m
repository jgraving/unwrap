function fig = plotLocusts(d, simulated, weight)
    % Headings of all locusts (grey) with those of locusts simulated from the
    % population of each model (blue), and the mixture weight of the first direction
    % of each locust. simulated is a cell array with the headings of the model with
    % one direction and with two, and weight is draws x locusts. Angles are drawn
    % clockwise, so that direction 1, at about -90 degrees, is on the left.
    blue = [0.18 0.39 0.68]; dark = [0.23 0.23 0.23]; grey = [0.75 0.75 0.75];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 2.6], ...
        'PaperUnits', 'inches', 'PaperSize', [7.2 2.6], 'PaperPosition', [0 0 7.2 2.6]);
    titles = {'One direction', 'Two directions'};
    letters = 'abc';
    numBins = 36;
    edges = linspace(-pi, pi, numBins + 1);
    middle = edges(1:end - 1) + pi/numBins;
    inBins = @(y) accumarray(min(numBins, floor((wrapPi(y(:)) + pi)/(2*pi/numBins)) + 1), 1, ...
        [numBins 1])'/numel(y)*numBins/(2*pi);
    observed = inBins(d.y);
    for i = 1:2
        ax = axes('Position', [(i - 1)*0.33, 0, 0.33, 1]);
        hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
        for b = 1:numBins
            arc = linspace(edges(b), edges(b + 1), 6);
            r = 1 + 2*observed(b);
            patch(ax, [sin(arc), r*sin(fliplr(arc))], [cos(arc), r*cos(fliplr(arc))], grey, ...
                'EdgeColor', 'none');
        end
        r = 1 + 2*inBins(simulated{i});
        closed = [1:numBins, 1];
        plot(ax, r(closed).*sin(middle(closed)), r(closed).*cos(middle(closed)), '-', ...
            'Color', blue, 'LineWidth', 1.2);
        angles = linspace(-pi, pi, 361);
        plot(ax, sin(angles), cos(angles), '-', 'Color', dark, 'LineWidth', 0.6);
        set(ax, 'XLim', [-1.9 1.9], 'YLim', [-1.6 2.2]);
        label(ax, 0, 0.72, 'forward', 7, 'normal', 'center');
        label(ax, -0.93, -0.05, 'group', 7, 'normal', 'left');
        label(ax, 0.93, -0.05, 'group', 7, 'normal', 'right');
        label(ax, 0, 2, titles{i}, 9, 'normal', 'center');
        label(ax, -1.8, 2, letters(i), 10, 'bold', 'left');
    end
    ax = axes('Position', [0.76 0.24 0.22 0.62]);
    hold(ax, 'on');
    [~, order] = sort(mean(weight, 1));
    for j = 1:d.J
        w = weight(:, order(j));
        [low, high] = shortestInterval(w, 0.90);
        plot(ax, [low high], [j j], '-', 'Color', blue, 'LineWidth', 0.8);
        plot(ax, mean(w), j, 'o', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 2);
    end
    set(ax, 'XLim', [0 1], 'YLim', [0 d.J + 1], 'YTick', [1 d.J], 'TickDir', 'out', ...
        'Box', 'off', 'LineWidth', 0.6, 'FontName', 'Arial', 'FontSize', 8);
    xlabel(ax, {'Mixture weight', 'of direction 1'}, 'FontName', 'Arial', 'FontSize', 8);
    ylabel(ax, 'Locust', 'FontName', 'Arial', 'FontSize', 8);
    label(ax, -0.25, 1.1*d.J, letters(3), 10, 'bold', 'left');
end

function label(ax, x, y, str, fontSize, weight, align)
    text(ax, x, y, str, 'FontName', 'Arial', 'FontSize', fontSize, 'FontWeight', weight, ...
        'HorizontalAlignment', align, 'VerticalAlignment', 'baseline');
end
