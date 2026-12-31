function summary = printSummary(fit, show)
    % Posterior summary of every parameter: mean, SD, 95% interval, R-hat and
    % ESS. Directions (in radians) are summarised after unwrapping. rhatRaw
    % is their R-hat before unwrapping, which can look like a lack of
    % convergence. Returns a struct with one value per parameter in each field.
    % Nothing is printed if show is false.
    if nargin < 2; show = true; end
    x = fit.draws;
    numChains = size(fit.chains, 3);
    nPar = size(x, 2);
    rhatRaw = zeros(nPar, 1);
    for p = 1:nPar
        rhatRaw(p) = rankRhat(reshape(x(:, p), [], numChains));
        if fit.isCirc(p); x(:, p) = unwrapCircular(x(:, p)); end
    end
    q = drawQuantiles(x, [0.025 0.975])';
    summary = struct('names', {fit.names(:)}, 'mean', mean(x)', 'sd', std(x)', ...
        'low', q(:, 1), 'high', q(:, 2), 'rhat', fit.check.rhat, 'rhatRaw', rhatRaw, ...
        'ess', fit.check.essBulk);
    if ~show; return; end
    fprintf('\n%s (directions unwrapped, radians)\n', fit.name);
    fprintf('%-32s %8s %8s %8s %8s %7s %9s %6s\n', ...
        'Parameter', 'Mean', 'SD', '2.5%', '97.5%', 'R-hat', 'R-hat raw', 'ESS');
    for p = 1:nPar
        fprintf('%-32s %8.3f %8.3f %8.3f %8.3f %7.3f %9.3f %6.0f\n', fit.names{p}, ...
            summary.mean(p), summary.sd(p), q(p, 1), q(p, 2), ...
            fit.check.rhat(p), rhatRaw(p), summary.ess(p));
    end
end
