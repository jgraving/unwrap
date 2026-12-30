function z = normalScores(x)
    % Replace the values of x by the Normal quantiles of their ranks (over all
    % values, with average ranks for ties)
    n = numel(x);
    [~, ~, group] = unique(x(:));
    count = accumarray(group, 1);
    last = cumsum(count);
    averageRank = last - (count - 1)/2;
    p = (averageRank(group) - 3/8)/(n + 1/4);
    z = reshape(sqrt(2)*erfinv(2*p - 1), size(x));
end
