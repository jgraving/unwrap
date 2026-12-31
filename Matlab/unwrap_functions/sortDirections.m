function [draws, names, isDirection] = sortDirections(chains, J, K)
    % Draws of the parameters that directionsLogPosterior estimates, on the scales
    % that are reported, from the output of sampleNUTS (draws x parameters x
    % chains). The two components have no order in the model. Here, component 1 is
    % the one with the smaller population direction, between -pi and pi, in every
    % draw. Check the convergence of these draws and not of the chains.
    %
    % names has the name of each column: mu0, kappaMu, kappa0 and sdKappa of each
    % component, the population's weight and sdWeight of component 1, and mu, kappa
    % (J columns per component) and weight of each individual. sdKappa and sdWeight
    % are SDs before the softplus and on the logit scale.
    [S, nPar, C] = size(chains);
    theta = reshape(permute(chains, [1 3 2]), S*C, nPar);
    ix = directionsParameters(J, K);
    mu0 = wrapPi(theta(:, ix.mu0(:)));
    kappaMu = exp(theta(:, ix.logKappaMu(:)));
    kappa0 = softplus(theta(:, ix.a0(:)));
    sdKappa = exp(theta(:, ix.logSdA(:)));
    mu = cell(1, K); kappa = cell(1, K);
    for k = 1:K
        mu{k} = wrapPi(theta(:, ix.direction(:, k)));
        kappa{k} = softplus(theta(:, ix.a0(k)) + sdKappa(:, k).*theta(:, ix.z(:, k)));
    end
    weights = zeros(S*C, 0); names = {};
    if K == 2
        sdWeight = exp(theta(:, ix.logSdB));
        logitWeight = theta(:, ix.b0) + sdWeight.*theta(:, ix.zB(:)');
        swap = mu0(:, 1) > mu0(:, 2);
        mu0(swap, :) = mu0(swap, [2 1]);
        kappaMu(swap, :) = kappaMu(swap, [2 1]);
        kappa0(swap, :) = kappa0(swap, [2 1]);
        sdKappa(swap, :) = sdKappa(swap, [2 1]);
        [mu{1}(swap, :), mu{2}(swap, :)] = deal(mu{2}(swap, :), mu{1}(swap, :));
        [kappa{1}(swap, :), kappa{2}(swap, :)] = deal(kappa{2}(swap, :), kappa{1}(swap, :));
        side = 1 - 2*swap; % the weight of the other component has the opposite logit
        weights = [logistic(side.*theta(:, ix.b0)), sdWeight, logistic(side.*logitWeight)];
        names = [{'weight0', 'sdWeight'}, repmat({'weight'}, 1, J)];
    end
    draws = [mu0, kappaMu, kappa0, sdKappa, mu{:}, kappa{:}, weights];
    names = [repelem({'mu0', 'kappaMu', 'kappa0', 'sdKappa'}, K), ...
        repmat({'mu'}, 1, J*K), repmat({'kappa'}, 1, J*K), names];
    isDirection = strcmp(names, 'mu0') | strcmp(names, 'mu');
    draws = permute(reshape(draws, S, C, []), [1 3 2]);
end
