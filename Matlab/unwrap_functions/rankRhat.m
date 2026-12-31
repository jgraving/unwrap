function rhat = rankRhat(x)
    % Rank-normalized split R-hat (Vehtari et al. 2021,
    % https://doi.org/10.1214/20-BA1221), as in ArviZ and the posterior package.
    % It compares the chains in their centre and in their spread, and returns
    % the larger value. Values up to 1.01 indicate convergence.
    % x holds the draws of one parameter, draws x chains, with at least two
    % chains. Use circularRhat for a direction.
    x = splitChains(x);
    rhat = max(basicRhat(normalScores(x)), basicRhat(normalScores(abs(x - median(x(:))))));
end

function rhat = basicRhat(x)
    n = size(x, 1);
    rhat = sqrt((n*var(mean(x, 1))/mean(var(x, 0, 1)) + n - 1)/n);
end
