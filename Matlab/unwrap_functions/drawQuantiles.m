function q = drawQuantiles(x, p)
    % Quantiles p (from 0 to 1) of the draws x, one row per quantile and one
    % column per column of x. For a vector x, the shape of the result is that of p.
    % The same values as quantile, which needs a
    % toolbox in older versions of MATLAB.
    oneSample = isvector(x);
    if oneSample; x = x(:); end
    n = size(x, 1);
    x = sort(x, 1);
    position = min(max(n*p(:) + 0.5, 1), n);
    low = floor(position);
    high = min(low + 1, n);
    q = x(low, :) + (position - low).*(x(high, :) - x(low, :));
    if oneSample; q = reshape(q, size(p)); end
end
