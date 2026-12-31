function check = checkConvergence(draws, stats, isDirection)
    % Convergence of every parameter, from the output of sampleNUTS. Prints the
    % worst values and warns if a check fails. isDirection marks the parameters
    % that are directions, whose diagnostics are computed on the circle.
    % check has the fields rhat, essBulk and essTail (one value per parameter)
    % and divergences.
    [~, nPar, numChains] = size(draws);
    check.rhat = zeros(nPar, 1);
    check.essBulk = zeros(nPar, 1);
    check.essTail = zeros(nPar, 1);
    for p = 1:nPar
        x = reshape(draws(:, p, :), [], numChains);
        if isDirection(p)
            check.rhat(p) = circularRhat(x);
            check.essBulk(p) = circularESS(x, 'bulk');
            check.essTail(p) = circularESS(x, 'tail');
        else
            check.rhat(p) = rankRhat(x);
            check.essBulk(p) = effectiveSampleSize(x, 'bulk');
            check.essTail(p) = effectiveSampleSize(x, 'tail');
        end
    end
    check.divergences = sum(stats.divergent(:));
    fprintf('Divergences: %d, highest R-hat: %.4f, lowest ESS: %.0f (bulk), %.0f (tail)\n', ...
        check.divergences, max(check.rhat), min(check.essBulk), min(check.essTail));
    passed = check.divergences == 0 && all(check.rhat <= 1.01) ...
        && all(check.essBulk >= 400) && all(check.essTail >= 400);
    if ~passed
        warning('The chains have not converged. Do not interpret the estimates.');
    end
end
