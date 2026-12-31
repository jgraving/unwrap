function yRep = simulateDirections(draws, names, d, newIndividuals)
    % Headings simulated from the output of sortDirections (first put the chains
    % below each other: draws x columns), one data set of the size of the data per
    % draw, for predictiveCheck.
    %
    %  newIndividuals  false: the same individuals, with their own estimates.
    %                  true: new individuals from the population, each with as many
    %                  headings as one of the observed individuals.
    S = size(draws, 1); J = d.J;
    column = @(name) draws(:, strcmp(names, name));
    mu0 = column('mu0');
    K = size(mu0, 2);
    mu = column('mu'); kappa = column('kappa'); weight = column('weight');
    if newIndividuals
        kappaMu = column('kappaMu'); kappa0 = column('kappa0'); sdKappa = column('sdKappa');
        for k = 1:K
            here = (k - 1)*J + (1:J);
            mu(:, here) = randVonMises(repmat(mu0(:, k), 1, J), repmat(kappaMu(:, k), 1, J));
            kappa(:, here) = softplus(log(expm1(kappa0(:, k))) + sdKappa(:, k).*randn(S, J));
        end
        if K == 2
            weight0 = column('weight0');
            weight = logistic(log(weight0./(1 - weight0)) + column('sdWeight').*randn(S, J));
        end
    end
    g = d.individual(:)';
    pick = g;
    if K == 2
        second = rand(S, numel(g)) >= weight(:, g);
        pick = g + J*second;
    end
    index = repmat((1:S)', 1, numel(g)) + S*(pick - 1); % position in mu and kappa
    yRep = randVonMises(mu(index), kappa(index));
end
