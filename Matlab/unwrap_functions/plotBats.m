function fig = plotBats(d, post)
    % Bearings of the steps under each treatment, observed (grey) and predicted
    % by the model for the same bats (blue), and the concentration and mixture
    % weight of a typical bat. d is the output of batData, post holds the draws of
    % BatHoming.m. Every bat has the same weight in the observed and the
    % predicted bearings.
    blue = [0.18 0.39 0.68]; dark = [0.23 0.23 0.23]; grey = [0.75 0.75 0.75];
    amber = [0.96 0.64 0];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 3.9], ...
        'PaperUnits', 'inches', 'PaperSize', [7.2 3.9], 'PaperPosition', [0 0 7.2 3.9]);
    letters = 'abcdef';
    names = strrep(d.names, 'control', 'Control');
    names = strrep(names, 'eye cover', 'Eye cover');
    angles = linspace(-pi, pi, 145)';
    use = round(linspace(1, size(post.mu, 1), 200));
    numBins = 36;
    edges = linspace(0, 2*pi, numBins + 1);
    bin = min(numBins, floor(mod(d.y, 2*pi)/(2*pi/numBins)) + 1);
    counts = accumarray([d.bat bin], 1, [d.J numBins]);
    observed = counts./sum(counts, 2)*numBins/(2*pi);
    for t = 1:4
        ax = axes('Position', [(t - 1)*0.25, 0.47, 0.25, 0.53]);
        hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
        bats = find(d.treatment == t);
        height = mean(observed(bats, :), 1);
        for b = 1:numBins
            arc = linspace(edges(b), edges(b + 1), 6);
            r = 1 + height(b);
            patch(ax, [sin(arc), r*sin(fliplr(arc))], [cos(arc), r*cos(fliplr(arc))], grey, ...
                'EdgeColor', 'none');
        end
        density = zeros(size(angles));
        for j = bats'
            kappa = post.kappaBat(use, j)'; w = post.weightBat(use, j)';
            component = exp(kappa.*(cos(angles - post.muBat(use, j)') - 1))./besseli(0, kappa, 1);
            density = density + mean(w.*component + 1 - w, 2)/(2*pi*numel(bats));
        end
        r = 1 + density;
        plot(ax, r.*sin(angles), r.*cos(angles), '-', 'Color', blue, 'LineWidth', 1.2);
        plot(ax, sin(angles), cos(angles), '-', 'Color', dark, 'LineWidth', 0.6);
        set(ax, 'XLim', [-1.7 1.7], 'YLim', [-1.4 2.2]);
        label(ax, 0, 0.75, 'goal', 7, 'normal', 'center');
        label(ax, 0, 2.05, names{t}, 9, 'normal', 'center');
        label(ax, -1.6, 2.05, letters(t), 10, 'bold', 'left');
    end
    x = {post.kappa, post.weight};
    titles = {'Concentration', 'Mixture weight'};
    for p = 1:2
        ax = axes('Position', [0.09 + 0.5*(p - 1), 0.10, 0.38, 0.31]);
        hold(ax, 'on');
        low = zeros(1, 4); high = low;
        for t = 1:4
            color = amber;
            if t == 1; color = grey*0.8; end
            [low(t), high(t)] = shortestInterval(x{p}(:, t), 0.90);
            plot(ax, [t t], [low(t) high(t)], '-', 'Color', color, 'LineWidth', 1.5);
            plot(ax, t, mean(x{p}(:, t)), 'o', 'Color', color, 'MarkerFaceColor', color, ...
                'MarkerSize', 5);
        end
        top = 1;
        if p == 1; top = 1.1*max(high); end
        set(ax, 'XLim', [0.5 4.5], 'YLim', [0 top], 'XTick', 1:4, 'XTickLabel', names, ...
            'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.6, 'FontName', 'Arial', 'FontSize', 8);
        ylabel(ax, titles{p}, 'FontName', 'Arial', 'FontSize', 8);
        label(ax, -0.1, 1.08*top, letters(4 + p), 10, 'bold', 'left');
    end
end

function label(ax, x, y, str, fontSize, weight, align)
    text(ax, x, y, str, 'FontName', 'Arial', 'FontSize', fontSize, 'FontWeight', weight, ...
        'HorizontalAlignment', align, 'VerticalAlignment', 'baseline');
end
