function [low, high] = shortestInterval(x, mass)
    % Shortest interval that holds the given share of the draws x (their
    % highest density interval). Unwrap draws of a direction first
    % (unwrapCircular).
    x = sort(x(:));
    n = numel(x);
    m = min(n - 1, max(1, floor(mass*n)));
    [~, i] = min(x(m + 1:end) - x(1:end - m));
    low = x(i);
    high = x(i + m);
end
