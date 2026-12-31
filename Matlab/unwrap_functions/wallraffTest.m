function [H, p] = wallraffTest(a, b)
    % Wallraff test: are two groups of headings (radians) equally dispersed? A
    % Kruskal-Wallis test of the angular distances of the headings from the mean
    % direction of their group, without a correction for ties.
    distances = @(y) abs(wrapPi(y(:) - circMean(y(:))));
    da = distances(a); db = distances(b);
    n = numel(da) + numel(db);
    [~, order] = sort([da; db]);
    ranks(order, 1) = 1:n;
    inA = (1:n)' <= numel(da);
    H = 12/(n*(n + 1))*(sum(ranks(inA))^2/numel(da) + sum(ranks(~inA))^2/numel(db)) - 3*(n + 1);
    p = erfc(sqrt(H/2)); % upper tail of a chi-squared with 1 degree of freedom
end
