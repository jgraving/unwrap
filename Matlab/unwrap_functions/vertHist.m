function vertHist(ax, x, ttl, lims, colr, refval)
    % Histogram of x within lims on a vertical axis, with a line at refval
    numBins = 30;
    width = (lims(2) - lims(1))/numBins;
    x = x(x >= lims(1) & x <= lims(2));
    bin = min(numBins, floor((x(:) - lims(1))/width) + 1);
    counts = accumarray(bin, 1, [numBins 1]);
    barh(ax, lims(1) + ((1:numBins)' - 0.5)*width, counts, 1, ...
        'FaceColor', 0.4*colr + 0.6, 'EdgeColor', 'none');
    hold(ax, 'on');
    plot(ax, [0 1.05*max([counts; 1])], [refval refval], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 4);
    set(ax, 'YLim', lims, 'XTick', [], 'TickDir', 'out', 'Box', 'off');
    title(ax, ttl);
end
