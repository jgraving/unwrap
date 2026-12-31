function [m, low, high] = meanDirectionInterval(y, level)
    % Mean direction of the headings y (radians) and its confidence interval, as
    % circ_confmean in CircStat. circ_mtest rejects a direction outside it.
    % level is 0.90 by default.
    if nargin < 2; level = 0.90; end
    n = numel(y);
    r = abs(mean(exp(1i*y(:))));
    c = 2*erfinv(level)^2; % quantile of a chi-squared with 1 degree of freedom
    if r <= sqrt(c/(2*n))
        error('The headings are too dispersed for a confidence interval.');
    end
    if r < 0.9
        t = sqrt(2*n*(2*(n*r)^2 - n*c)/(4*n - c));
    else
        t = sqrt(n^2 - (n^2 - (n*r)^2)*exp(c/n));
    end
    m = circMean(y(:));
    low = m - acos(t/(n*r));
    high = m + acos(t/(n*r));
end
