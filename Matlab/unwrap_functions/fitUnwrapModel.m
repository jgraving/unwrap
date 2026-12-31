function fit = fitUnwrapModel(m, opts, name)
    % Fit a model of makeModel or makeIndividualModel with sampleNUTS, and check
    % its convergence.
    %
    %  m      model struct
    %  opts   struct with the fields numChains, numWarmup, numSamples and
    %         targetAccept. startMu (optional) holds starting values for the
    %         coefficients of the mean direction (the columns of Xmu), the same in
    %         all chains. The other parameters start at random values
    %  name   name of the model, for the printed output
    %
    % fit has the fields
    %  draws    draws x parameters, all chains below each other, on the scales
    %           that the summaries report
    %  names    name of each column of draws (see getDraw)
    %  isCirc   whether a column is a direction
    %  pooled   the same draws of the parameters of unwrapLogPosterior
    %  chains   the draws of the sampler, draws x parameters x chains
    %  check    output of checkConvergence for the columns of draws
    m = indexModel(m);
    fprintf('\nFitting %s (%d parameters)\n', name, m.nPar);
    toTheta = eye(m.nPar); % parameters of the model from those of the sampler
    if ~isempty(m.bFromC)
        toTheta(m.iB, m.iB) = m.bFromC;
        toTheta(m.iB, m.iMu) = m.bFromMu;
    end
    % The posterior repeats every full turn in the individual directions, and in
    % a coefficient with a von Mises prior whose predictor holds whole numbers
    opts.isDirection = false(m.nPar, 1);
    opts.isDirection(m.iB) = true;
    for p = 1:m.Pmu
        opts.isDirection(m.iMu(p)) = m.muPrior(p, 1) == 2 && all(m.Xmu(:, p) == round(m.Xmu(:, p)));
    end
    start = -2 + 4*rand(m.nPar, opts.numChains); % as Stan: uniform(-2, 2)
    if isfield(opts, 'startMu')
        start(m.iMu, :) = repmat(opts.startMu(:), 1, opts.numChains);
    end
    [chains, stats] = sampleNUTS(@(c) transformed(c, toTheta, m), start, opts);
    [S, ~, C] = size(chains);
    fit.name = name;
    fit.m = m;
    fit.chains = chains;
    fit.stats = stats;
    fit.pooled = reshape(permute(chains, [1 3 2]), S*C, m.nPar)*toTheta';
    [fit.draws, fit.names, fit.isCirc] = derivedDraws(fit.pooled, m);
    fit.check = checkConvergence(permute(reshape(fit.draws, S, C, []), [1 3 2]), ...
        stats, fit.isCirc);
end

function [lp, grad] = transformed(c, toTheta, m)
    [lp, grad] = unwrapLogPosterior(toTheta*c, m);
    grad = toTheta'*grad;
end
