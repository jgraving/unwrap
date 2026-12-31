function [LL, parts] = mixtureLogLik(draws, y)
    % Log-likelihood of every heading under the mixture of mixtureLogPosterior, as
    % a draws x headings matrix. draws has one row per draw of theta. For a single
    % draw, parts has the logarithm of weight times density of each component, as a
    % headings x components matrix.
    b = draws(:, 5);
    logWeight = [-softplus(-b), -softplus(b)];
    first = component(1); second = component(2);
    LL = max(first, second) + log1p(exp(-abs(first - second)));
    parts = [first(1, :)', second(1, :)'];

    function values = component(k)
        kappa = softplus(draws(:, 2 + k));
        values = logWeight(:, k) + kappa.*cos(y(:)' - draws(:, k)) - log(2*pi) - logBesselI0(kappa);
    end
end
