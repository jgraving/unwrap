function m = headingModel(d, effect)
    % Model of the headings of AnalyzeYourData.m, from headingData.
    %
    % effect says what the treatment can change: 'none', 'direction',
    % 'concentration' or 'both'. If the headings have individuals, each has its
    % own direction and concentration, and its own response to the treatment.
    %
    % Priors, all before the softplus link where there is one:
    %  mean direction of the control        uniform on the circle
    %  change in mean direction             Normal(0, pi/2)
    %  concentration, within and between    Normal(3, 3): 90% of the prior is
    %    individuals                        between 0.1 and 8
    %  changes in these concentrations      Normal(0, 3)
    %  SD of the concentration between      half Student-t(3, 0, 1)
    %    individuals, and of its change
    onMu = any(strcmp(effect, {'direction', 'both'}));
    onKappa = any(strcmp(effect, {'concentration', 'both'}));
    if ~(onMu || onKappa || strcmp(effect, 'none'))
        error('effect must be ''none'', ''direction'', ''concentration'' or ''both''.');
    end
    if (onMu || onKappa) && isempty(d.treated)
        error('The data have no treatment, so effect must be ''none''.');
    end
    muPrior = [2 0 1e-16; 1 0 pi/2];
    kappaPrior = [3 3; 0 3];
    if ~isempty(d.individual)
        x = d.treated;
        if isempty(x); x = zeros(numel(d.y), 1); end
        m = makeIndividualModel(d.y, d.individual, 'x', x, ...
            'muTreatment', onMu, 'kappaTreatment', onKappa, ...
            'beta0Prior', muPrior(1:1 + onMu, :), 'kappaPrior', kappaPrior(1:1 + onKappa, :), ...
            'kappaMuPrior', [1 3 3; 1 0 3], 'sdScale', ones(1 + onKappa, 1));
        return
    end
    X = [ones(numel(d.y), 1), d.treated];
    muNames = {'b_beta0_Intercept', 'b_beta0_x'};
    kNames = {'b_kappa_Intercept', 'b_kappa_x'};
    m = makeModel(d.y, ...
        'Xmu', X(:, 1:1 + onMu), 'muNames', muNames(1:1 + onMu), 'muPrior', muPrior(1:1 + onMu, :), ...
        'Xk', X(:, 1:1 + onKappa), 'kNames', kNames(1:1 + onKappa), ...
        'kPrior', kappaPrior(1:1 + onKappa, :));
end
