function [lp, grad] = beetleLogPosterior(theta, d)
    % Log posterior and gradient of the main model of the beetle example
    % (model_light in the Python notebook):
    %
    %  y ~ vonMises(mu, kappa)
    %  mu    = mOff(individual) with the light off, mOn + b(individual) with it on
    %  kappa = softplus(a0 + sd0*z0(individual) + light*(a1 + sd1*z1(individual)))
    %
    %  mOff, mOn ~ uniform on the circle    b ~ vonMises(0, kappaMu)
    %  kappaMu ~ LogNormal(log(30), 0.5)    a0 ~ Normal(inverse softplus of 5, 1)
    %  a1 ~ Normal(0, 1)    sd0, sd1 ~ HalfNormal(1)    z0, z1 ~ Normal(0, 1)
    %
    % kappaMu, sd0 and sd1 are sampled on the log scale (with their Jacobians).
    % beetleParameters gives the position of each parameter in theta.
    ix = beetleParameters(d.J);
    g = d.individual;
    on = d.light;
    off = 1 - on;
    mOff = theta(ix.mOff); b = theta(ix.b);
    kappaMu = exp(theta(ix.logKappaMu));
    sd = exp(theta(ix.logSd));
    z0 = theta(ix.z0); z1 = theta(ix.z1);

    % Likelihood. It depends on mu only through cos(y - mu): no wrapping needed
    mu = off.*mOff(g) + on.*(theta(ix.mOn) + b(g));
    eta = theta(ix.a0) + sd(1)*z0(g) + on.*(theta(ix.a1) + sd(2)*z1(g));
    kappa = softplus(eta);
    lp = sum(kappa.*cos(d.y - mu) - log(2*pi) - logBesselI0(kappa));

    % Priors
    a0Mean = log(expm1(5));
    logKappaMu = theta(ix.logKappaMu);
    lp = lp + sum(kappaMu*cos(b) - log(2*pi) - logBesselI0(kappaMu)) ...
        - 0.5*((logKappaMu - log(30))/0.5)^2 ...
        - 0.5*(theta(ix.a0) - a0Mean)^2 - 0.5*theta(ix.a1)^2 ...
        - 0.5*sum(sd.^2) + sum(theta(ix.logSd)) - 0.5*sum(z0.^2) - 0.5*sum(z1.^2);

    % Gradient
    dMu = kappa.*sin(d.y - mu);
    dEta = (cos(d.y - mu) - A1(kappa)).*logistic(eta);
    dEta0 = accumarray(g, dEta, [d.J 1]);
    dEta1 = accumarray(g, dEta.*on, [d.J 1]);
    dB = accumarray(g, dMu.*on, [d.J 1]);
    grad = zeros(numel(theta), 1);
    grad(ix.mOn) = sum(dB);
    grad(ix.mOff) = accumarray(g, dMu.*off, [d.J 1]);
    grad(ix.b) = dB - kappaMu*sin(b);
    grad(ix.logKappaMu) = kappaMu*(sum(cos(b)) - d.J*A1(kappaMu)) - (logKappaMu - log(30))/0.25;
    grad(ix.a0) = sum(dEta0) - (theta(ix.a0) - a0Mean);
    grad(ix.a1) = sum(dEta1) - theta(ix.a1);
    grad(ix.logSd) = sd.*[sum(dEta0.*z0); sum(dEta1.*z1)] - sd.^2 + 1;
    grad(ix.z0) = sd(1)*dEta0 - z0;
    grad(ix.z1) = sd(2)*dEta1 - z1;
end
