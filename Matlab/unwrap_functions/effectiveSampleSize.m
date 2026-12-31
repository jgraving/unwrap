function ess = effectiveSampleSize(x, kind)
    % Effective sample size (Vehtari et al. 2021,
    % https://doi.org/10.1214/20-BA1221), as in ArviZ and the posterior package.
    % x holds the draws of one parameter, draws x chains. kind is
    %  'bulk'  for the centre of the posterior (default)
    %  'tail'  for its 5% and 95% quantiles, the smaller of the two
    %  'mean'  for the posterior mean
    % Values of at least 400 are enough for most summaries. Use circularESS
    % for a direction.
    if nargin < 2; kind = 'bulk'; end
    switch kind
        case 'bulk'
            ess = essOfMean(normalScores(splitChains(x)));
        case 'tail'
            ess = min(essOfMean(splitChains(double(x <= linearQuantile(x, 0.05)))), ...
                essOfMean(splitChains(double(x <= linearQuantile(x, 0.95)))));
        case 'mean'
            ess = essOfMean(splitChains(x));
        otherwise
            error('kind must be ''bulk'', ''tail'' or ''mean''.');
    end
end

function ess = essOfMean(x)
    [n, numChains] = size(x);
    if max(x(:)) - min(x(:)) <= 1e-15*max(abs(x(:))) % all draws are equal
        ess = n*numChains;
        return
    end
    % Autocovariance of each chain at lags 0 to n - 1, with a Fourier transform
    centred = x - mean(x, 1);
    f = fft(centred, 2^nextpow2(2*n));
    acov = real(ifft(abs(f).^2));
    acov = mean(acov(1:n, :), 2)/n;
    within = acov(1)*n/(n - 1);
    total = acov(1) + var(mean(x, 1)); % var of one chain mean is 0
    rho = 1 - (within - acov)/total;
    rho(1) = 1;

    % Sum the autocorrelations in pairs, up to the first negative pair, and
    % keep the sums from increasing (Geyer's initial monotone sequence)
    numPairs = floor((n - 1)/2);
    pairs = rho(1:2:2*numPairs - 1) + rho(2:2:2*numPairs);
    last = find(pairs <= 0, 1) - 1;
    if isempty(last); last = numPairs - 1; end
    tau = -1 + 2*sum(cummin(pairs(1:last)));
    if last > 0
        tau = tau + max(rho(2*last + 1), 0); % the even lag of the next pair
    end
    tau = max(tau, 1/log10(n*numChains));
    ess = n*numChains/tau;
end

function q = linearQuantile(x, p)
    % Quantile with linear interpolation between the order statistics
    x = sort(x(:));
    h = 1 + (numel(x) - 1)*p;
    i = min(floor(h), numel(x) - 1);
    q = x(i) + (h - i)*(x(i + 1) - x(i));
end
