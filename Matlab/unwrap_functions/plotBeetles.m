function fig = plotBeetles(d, post)
    % Directions of each beetle with the light off and on, the direction that
    % the model predicts for a new beetle, and the concentrations.
    % d is the data (beetleData), post the draws of BeetleLightPollution.m.
    grey = [0.62 0.62 0.62]; amber = [0.96 0.64 0]; blue = [0.18 0.39 0.68];
    dark = [0.23 0.23 0.23];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 2.9], ...
        'PaperUnits', 'inches', 'PaperSize', [7.2 2.9], 'PaperPosition', [0 0 7.2 2.9]);

    % Density of the mean direction of a new beetle: uniform with the light
    % off, von Mises around the population direction with the light on
    angles = linspace(-pi, pi, 361);
    density = zeros(1, 361);
    use = 1:max(1, floor(numel(post.mOn)/1000)):numel(post.mOn);
    for s = use
        density = density + exp(post.kappaMu(s)*cos(angles - post.mOn(s)) ...
            - log(2*pi) - logBesselI0(post.kappaMu(s)))/numel(use);
    end
    ringPanel([0.00 0.01 0.37 0.95], 'a', 'Light off', d, 0, post.mOff, ...
        angles, ones(1, 361)/(2*pi), grey, blue, dark);
    ringPanel([0.35 0.01 0.37 0.95], 'b', 'Light on', d, 1, post.mOnIndividual, ...
        angles, density, amber, blue, dark);

    ax = axes('Position', [0.80 0.27 0.18 0.55]);
    hold(ax, 'on');
    x = {post.kappaOff, post.kappaOn, post.kappaMu};
    colors = {grey, amber, amber};
    for i = 1:3
        [low, high] = shortestInterval(x{i}, 0.90);
        plot(ax, [i i], [low high], '-', 'Color', colors{i}, 'LineWidth', 1.5);
        plot(ax, i, mean(x{i}), 'o', 'Color', colors{i}, 'MarkerFaceColor', colors{i}, ...
            'MarkerSize', 5);
    end
    yl = [0 1.1*high];
    set(ax, 'XLim', [0.5 3.5], 'YLim', yl, 'XTick', 1:3, 'XTickLabel', {'off', 'on', 'on'}, ...
        'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.6, 'FontName', 'Arial', 'FontSize', 8);
    ylabel(ax, 'Concentration', 'FontName', 'Arial', 'FontSize', 8);
    label(ax, 1.5, -0.24*yl(2), {'within', 'individuals'}, 8, 'normal', 'center');
    label(ax, 3, -0.24*yl(2), {'between', 'individuals'}, 8, 'normal', 'center');
    label(ax, -0.9, 1.1*yl(2), 'c', 10, 'bold', 'left');
end

function ringPanel(position, letter, name, d, light, directions, angles, density, color, blue, dark)
    % Ring with north at the top, clockwise. Inside: one circle per beetle with
    % its directions (dots) and the 90% interval of its mean direction (arc).
    % Outside: the predicted density of the mean direction of a new beetle.
    ax = axes('Position', position);
    hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
    r = 1 + 0.45*density;
    patch(ax, [r.*sin(angles), fliplr(sin(angles))], [r.*cos(angles), fliplr(cos(angles))], ...
        blue, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    plot(ax, r.*sin(angles), r.*cos(angles), '-', 'Color', blue, 'LineWidth', 1);
    plot(ax, sin(angles), cos(angles), '-', 'Color', dark, 'LineWidth', 0.6);
    for j = 1:d.J
        radius = 0.25 + 0.65*(j - 1)/(d.J - 1);
        plot(ax, radius*sin(angles), radius*cos(angles), '-', 'Color', [0.9 0.9 0.9], ...
            'LineWidth', 0.4);
        [low, high] = shortestInterval(unwrapCircular(directions(:, j)), 0.90);
        arc = linspace(low, high, 60);
        plot(ax, radius*sin(arc), radius*cos(arc), '-', 'Color', color, 'LineWidth', 2.5);
        y = d.y(d.individual == j & d.light == light);
        plot(ax, radius*sin(y), radius*cos(y), '.', 'Color', dark, 'MarkerSize', 4);
    end
    set(ax, 'XLim', [-1.75 1.75], 'YLim', [-1.6 1.8]);
    label(ax, 0, 1.3, 'N', 8, 'normal', 'center');
    label(ax, 0, 1.75, name, 9, 'normal', 'center');
    label(ax, -1.6, 1.75, letter, 10, 'bold', 'left');
end

function label(ax, x, y, str, fontSize, weight, align)
    text(ax, x, y, str, 'FontName', 'Arial', 'FontSize', fontSize, 'FontWeight', weight, ...
        'HorizontalAlignment', align);
end
