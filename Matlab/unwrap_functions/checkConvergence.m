function [rhat, ess] = checkConvergence(draws, stats, isDirection)
    % R-hat and effective sample size of every parameter, from the output of
    % sampleNUTS. Prints the worst values and warns if a check fails.
    % isDirection marks the parameters that are directions. They are unwrapped
    % first, because chains at theta and theta + 2*pi agree.
    [~, nPar, numChains] = size(draws);
    rhat = zeros(nPar, 1);
    ess = zeros(nPar, 1);
    for p = 1:nPar
        x = reshape(draws(:, p, :), [], numChains);
        if isDirection(p)
            x = reshape(unwrapCircular(x(:)), [], numChains);
        end
        rhat(p) = rhatClassic(x);
        ess(p) = estimateESS(reshape(x, [], 1, numChains));
    end
    numDivergent = sum(stats.divergent(:));
    fprintf('Divergences: %d, largest R-hat: %.3f, smallest ESS: %.0f\n', ...
        numDivergent, max(rhat), min(ess));
    if numDivergent > 0 || max(rhat) > 1.01 || min(ess) < 400
        warning('The chains have not converged. Do not interpret the estimates.');
    end
end
