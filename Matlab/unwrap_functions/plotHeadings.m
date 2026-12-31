function fig = plotHeadings(d, post)
    % One ring per condition of headingData, with zero at the top and clockwise.
    % Outside the ring: every heading (dots) and the density that the model
    % predicts for the headings of a typical individual with the population's
    % direction. Inside: the mean vector of the headings of each individual, or
    % of all headings (grey), and the mean direction of the population with its
    % 90% interval (blue). post is the output of headingEstimates.
    blue = [0.18 0.39 0.68]; dark = [0.23 0.23 0.23]; grey = [0.62 0.62 0.62];
    numConditions = numel(d.conditionNames);
    widthInches = 2.6*numConditions;
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 widthInches 2.8], ...
        'PaperUnits', 'inches', 'PaperSize', [widthInches 2.8], ...
        'PaperPosition', [0 0 widthInches 2.8]);
    angles = linspace(-pi, pi, 361);
    use = round(linspace(1, size(post.mu, 1), 500));
    density = zeros(numConditions, 361);
    for c = 1:numConditions
        for s = use
            k = post.kappa(s, c);
            density(c, :) = density(c, :) + exp(k*cos(angles - post.mu(s, c)) ...
                - log(2*pi) - logBesselI0(k))/numel(use);
        end
    end
    density = 0.5*density/max(density(:));
    for c = 1:numConditions
        ax = axes('Position', [(c - 1)/numConditions, 0, 1/numConditions, 1]);
        hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
        inCondition = true(size(d.y));
        if numConditions == 2; inCondition = d.treated == c - 1; end
        r = 1 + density(c, :);
        patch(ax, [r.*sin(angles), fliplr(sin(angles))], [r.*cos(angles), fliplr(cos(angles))], ...
            blue, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        plot(ax, sin(angles), cos(angles), '-', 'Color', dark, 'LineWidth', 0.6);
        drawHeadings(ax, d.y(inCondition), dark);

        group = ones(size(d.y));
        if ~isempty(d.individual); group = d.individual; end
        for j = unique(group(inCondition))'
            v = mean(exp(1i*d.y(inCondition & group == j)));
            plot(ax, [0 imag(v)], [0 real(v)], '-', 'Color', grey, 'LineWidth', 1);
        end
        mu = unwrapCircular(post.mu(:, c));
        [low, high] = shortestInterval(mu, 0.90);
        arc = linspace(low, high, 100);
        plot(ax, 0.93*sin(arc), 0.93*cos(arc), '-', 'Color', blue, 'LineWidth', 2);
        plot(ax, 0.93*sin(mean(mu)), 0.93*cos(mean(mu)), 'o', 'Color', blue, ...
            'MarkerFaceColor', blue, 'MarkerSize', 4);
        set(ax, 'XLim', [-2 2], 'YLim', [-1.95 2.35]);
        text(ax, 0, 2.2, d.conditionNames{c}, 'FontName', 'Arial', 'FontSize', 9, ...
            'HorizontalAlignment', 'center', 'Interpreter', 'none');
        text(ax, 0, 0.72, ['0' char(176)], 'FontName', 'Arial', 'FontSize', 7, 'HorizontalAlignment', 'center');
    end
end

function drawHeadings(ax, y, color)
    % Dots on rims outside the density, stacked in bins of 5 degrees
    bin = mod(round(y/(2*pi/72)), 72);
    step = min(0.05, 0.4/max(accumarray(bin + 1, 1)));
    for b = unique(bin)'
        r = 1.55 + step*(0:sum(bin == b) - 1);
        plot(ax, r*sin(b*2*pi/72), r*cos(b*2*pi/72), '.', 'Color', color, 'MarkerSize', 5);
    end
end
