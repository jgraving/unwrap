function plotRing(ax, y, fit, color, name)
    % One ring plot, with zero at the top and clockwise: headings y (dots), and,
    % if fit is not empty, the density of the headings that the model predicts and
    % the mean direction with its 90% interval (arc inside the ring).
    %
    %  fit   struct with the posterior draws mu and kappa (one column per
    %        component of a mixture) and, for a mixture, weight. truth (optional)
    %        has the true mean directions, drawn as dashed lines, and expected
    %        (optional) an expected direction, drawn in red
    dark = [0.23 0.23 0.23]; grey = [0.75 0.75 0.75];
    hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
    angles = linspace(-pi, pi, 361);
    base = 0.7; rim = 1.55;
    plot(ax, base*sin(angles), base*cos(angles), '-', 'Color', grey, 'LineWidth', 0.6);
    plot(ax, rim*sin(angles), rim*cos(angles), '-', 'Color', grey, 'LineWidth', 0.6);
    if ~isempty(fit)
        if ~isfield(fit, 'weight'); fit.weight = ones(size(fit.mu)); end
        use = round(linspace(1, size(fit.mu, 1), 500));
        density = zeros(1, 361);
        for k = 1:size(fit.mu, 2)
            kappa = fit.kappa(use, k);
            density = density + mean(fit.weight(use, k).*exp(kappa.*cos(angles - fit.mu(use, k)) ...
                - log(2*pi) - logBesselI0(kappa)), 1);
            mu = unwrapCircular(fit.mu(:, k));
            [low, high] = shortestInterval(mu, 0.90);
            arc = linspace(low, high, 100);
            plot(ax, 0.55*sin(arc), 0.55*cos(arc), '-', 'Color', color, 'LineWidth', 2);
            plot(ax, 0.55*sin(mean(mu)), 0.55*cos(mean(mu)), 'o', 'Color', color, ...
                'MarkerFaceColor', color, 'MarkerSize', 4);
        end
        r = base + 0.75*density;
        patch(ax, [r.*sin(angles), base*fliplr(sin(angles))], ...
            [r.*cos(angles), base*fliplr(cos(angles))], color, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
        plot(ax, r.*sin(angles), r.*cos(angles), '-', 'Color', color, 'LineWidth', 0.8);
        if isfield(fit, 'truth')
            for angle = fit.truth(:)'
                plot(ax, 0.42*[0 sin(angle)], 0.42*[0 cos(angle)], '--', 'Color', dark, 'LineWidth', 1);
            end
        end
        if isfield(fit, 'expected')
            plot(ax, 0.42*[0 sin(fit.expected)], 0.42*[0 cos(fit.expected)], '-', ...
                'Color', [0.76 0.23 0.13], 'LineWidth', 1);
        end
    end
    bin = mod(round(y(:)/(2*pi/72)), 72); % stack headings within 5 degrees
    for b = unique(bin)'
        here = y(bin == b);
        r = rim + 0.075*(0:numel(here) - 1)';
        plot(ax, r.*sin(here(:)), r.*cos(here(:)), '.', 'Color', dark, 'MarkerSize', 6);
    end
    limit = 2.3;
    set(ax, 'XLim', limit*[-1 1], 'YLim', limit*[-1 1]);
    text(ax, 0, 2.55, name, 'FontName', 'Arial', 'FontSize', 8, 'HorizontalAlignment', 'center');
    text(ax, 0, 1.25, '0°', 'FontName', 'Arial', 'FontSize', 6, 'HorizontalAlignment', 'center');
end
