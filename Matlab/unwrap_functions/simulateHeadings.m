function yRep = simulateHeadings(fit, newIndividuals)
    % Headings simulated from a fit of fitUnwrapModel: one data set of the size of
    % the data per posterior draw, for predictiveCheck.
    %
    %  newIndividuals  false (default): the same individuals, with their own
    %                  estimates. true: new individuals from the population, which
    %                  also checks the variation between individuals.
    %
    % yRep is draws x headings, radians.
    if nargin < 2; newIndividuals = false; end
    m = fit.m;
    S = size(fit.pooled, 1);
    mu = zeros(S, m.N); kappa = zeros(S, m.N);
    if newIndividuals; cells = headingCells(m); end
    for s = 1:S
        theta = fit.pooled(s, :)';
        etaMu = m.Xmu*theta(m.iMu);
        etaK = m.Xk*theta(m.iK);
        if newIndividuals
            for gI = 1:numel(m.groups)
                offsets = randVonMises(0, offsetConcentration(theta, m, gI)*ones(size(m.groups(gI).A, 1), 1));
                here = cells.offsetGroup(cells.ofHeading) == gI;
                etaMu(here) = etaMu(here) + offsets(cells.offsetRow(cells.ofHeading(here)));
            end
            if m.R > 0; theta(m.iZ) = randn(numel(m.iZ), 1); end
        else
            etaMu = etaMu + m.Zb*theta(m.iB);
        end
        if m.R > 0
            r = randomEffects(theta, m);
            etaK = etaK + sum(m.Zr .* r(m.g, :), 2);
        end
        mu(s, :) = etaMu';
        kappa(s, :) = softplus(etaK)';
    end
    yRep = randVonMises(mu, kappa);
end
