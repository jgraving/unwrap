function [lp, grad] = bearLogPosterior(theta, d, Xc)
    % Log posterior and gradient of a multilevel logistic regression:
    %
    %  success ~ Binomial(trials, p)
    %  logit(p) = b0 + Xc*b + sd*z(site)
    %  b0 ~ Normal(-6, 2)    b ~ Normal(0, 1)    sd ~ HalfNormal(1)
    %  z ~ Normal(0, 1)
    %
    % Xc holds the centred predictors (dailyCycles).
    % theta = [b0; b; log(sd); z]. The priors are those of the Python notebook.
    K = size(Xc, 2);
    b = theta(2:K + 1);
    sd = exp(theta(K + 2));
    z = theta(K + 3:end);
    eta = theta(1) + Xc*b + sd*z(d.site);
    lp = sum(d.success.*eta - d.trials.*softplus(eta)) ...
        - 0.5*((theta(1) + 6)/2)^2 - 0.5*sum(b.^2) - 0.5*sd^2 + theta(K + 2) - 0.5*sum(z.^2);
    dEta = d.success - d.trials.*logistic(eta);
    dSite = accumarray(d.site, dEta, [d.J 1]);
    grad = [sum(dEta) - (theta(1) + 6)/4
            Xc'*dEta - b
            sd*sum(dSite.*z) - sd^2 + 1
            sd*dSite - z];
end
