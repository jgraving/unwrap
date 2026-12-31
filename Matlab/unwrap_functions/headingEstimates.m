function post = headingEstimates(fit, d)
    % Draws of the quantities of interest from a fit of headingModel, and their
    % table. d is the output of headingData.
    %
    % post has one column per condition (control, treatment) in the fields
    %  mu       mean direction of the population, radians
    %  kappa    concentration of the headings of a typical individual
    %  kappaMu  concentration of the mean directions of the individuals
    %           (empty without individuals)
    numConditions = numel(d.conditionNames);
    post.mu = withEffect('b_beta0_Intercept', 'b_beta0_x');
    post.kappa = softplus(withEffect('b_kappa_Intercept', 'b_kappa_x'));
    post.kappaMu = [];
    if ~isempty(d.individual)
        post.kappaMu = getDraw(fit, 'kappa_mu');
        changed = getDraw(fit, 'kappa_mu_x');
        if isempty(changed); changed = post.kappaMu; end
        if numConditions == 2; post.kappaMu = [post.kappaMu, changed]; end
    end

    rows = cell(0, 3);
    addRows('Mean direction (degrees)', post.mu, 'direction');
    if numConditions == 2
        rows(end + 1, :) = {'  change (degrees, positive is clockwise)', post.mu(:, 2) - post.mu(:, 1), 'rotation'};
    end
    if isempty(d.individual)
        addRows('Concentration', post.kappa, 'number');
        addChange(post.kappa);
        addRows('Mean resultant length', A1(post.kappa), 'number');
    else
        addRows('Within-individual concentration', post.kappa, 'number');
        addChange(post.kappa);
        addRows('Within-individual mean resultant length', A1(post.kappa), 'number');
        addRows('Between-individual concentration', post.kappaMu, 'number');
        addChange(post.kappaMu);
    end
    printEstimates(rows);

    function x = withEffect(intercept, change)
        x = getDraw(fit, intercept);
        if numConditions == 2
            effect = getDraw(fit, change);
            if isempty(effect); effect = 0; end
            x = [x, x + effect];
        end
    end

    function addRows(name, x, kind)
        for c = 1:numConditions
            label = name;
            if numConditions == 2; label = [name ', ' d.conditionNames{c}]; end
            rows(end + 1, :) = {label, x(:, c), kind};
        end
    end

    function addChange(x)
        if numConditions == 2
            rows(end + 1, :) = {'  change', x(:, 2) - x(:, 1), 'number'};
        end
    end
end
