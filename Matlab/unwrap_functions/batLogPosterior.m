function [lp, grad] = batLogPosterior(theta, d)
    % Log posterior and gradient of the mixture model of the bat example
    % (vmu_model in Python). A step belongs to the von Mises component with
    % probability w, and otherwise has any bearing:
    %
    %  y ~ w*vonMises(mu, kappa) + (1 - w)*uniform
    %  mu       = direction(bat) ~ vonMises(mu0 + muTreatment, kappaMu)
    %  kappa    = softplus(a0 + aTreatment + sdA*zA(bat))
    %  logit(w) = b0 + bTreatment + sdB*zB(bat)
    %
    %  mu0 ~ vonMises(0, 1)    muTreatment ~ vonMises(0, 2)
    %  kappaMu ~ LogNormal(log(30), 0.5)
    %  a0 ~ Normal(inverse softplus of 5, 1)    b0 ~ Normal(logit of 0.8, 1)
    %  aTreatment, bTreatment ~ Normal(0, 1)    sdA, sdB ~ HalfNormal(1)
    %  zA, zB ~ Normal(0, 1)
    %
    % Each bat had one treatment, and the effects are differences from the
    % control. kappaMu, sdA and sdB are sampled on the log scale (with their
    % Jacobians). batParameters gives the position of each parameter in theta.
    ix = batParameters(d.J);
    X = double(d.treatment == 2:4); % bats x treatments, zero for the control
    kappaMu = exp(theta(ix.logKappaMu));
    sdA = exp(theta(ix.logSdA)); zA = theta(ix.zA);
    sdB = exp(theta(ix.logSdB)); zB = theta(ix.zB);
    direction = theta(ix.direction);

    % Likelihood, from the parameters of each bat
    etaKappa = theta(ix.a0) + X*theta(ix.aTreatment) + sdA*zA;
    kappa = softplus(etaKappa);
    etaW = theta(ix.b0) + X*theta(ix.bTreatment) + sdB*zB;
    i0 = besseli(0, kappa, 1); % scaled by exp(-kappa)
    logDirected = -softplus(-etaW) - log(i0); % log(w) and the constant of the density
    logUniform = -softplus(etaW);
    delta = d.y - direction(d.bat);
    c = cos(delta);
    k = kappa(d.bat);
    a = logDirected(d.bat) + k.*(c - 1);
    b = logUniform(d.bat);
    top = max(a, b);
    total = top + log1p(exp(-abs(a - b)));
    lp = sum(total) - numel(d.y)*log(2*pi);
    p = exp(a - total); % probability that the step is of the von Mises component

    % Gradient of the likelihood for each bat
    dDirection = accumarray(d.bat, p.*k.*sin(delta), [d.J 1]);
    dKappa = accumarray(d.bat, p.*c, [d.J 1]) ...
        - accumarray(d.bat, p, [d.J 1]).*besseli(1, kappa, 1)./i0;
    dEtaKappa = dKappa.*logistic(etaKappa);
    dEtaW = accumarray(d.bat, p, [d.J 1]) - accumarray(d.bat, 1, [d.J 1]).*logistic(etaW);

    % Priors
    mu0 = theta(ix.mu0); muTreatment = theta(ix.muTreatment);
    offset = direction - mu0 - X*muTreatment;
    logKappaMu = theta(ix.logKappaMu);
    a0Mean = log(expm1(5)); b0Mean = log(0.8/0.2);
    normals = [theta(ix.a0) - a0Mean; theta(ix.aTreatment); zA; ...
        theta(ix.b0) - b0Mean; theta(ix.bTreatment); zB; sdA; sdB];
    lp = lp + cos(mu0) + 2*sum(cos(muTreatment)) ...
        + kappaMu*sum(cos(offset)) - d.J*logBesselI0(kappaMu) ...
        - 0.5*((logKappaMu - log(30))/0.5)^2 ...
        - 0.5*sum(normals.^2) + theta(ix.logSdA) + theta(ix.logSdB);

    grad = zeros(ix.total, 1);
    dOffset = -kappaMu*sin(offset);
    grad(ix.direction) = dDirection + dOffset;
    grad(ix.mu0) = -sin(mu0) - sum(dOffset);
    grad(ix.muTreatment) = -2*sin(muTreatment) - X'*dOffset;
    grad(ix.logKappaMu) = kappaMu*(sum(cos(offset)) - d.J*A1(kappaMu)) ...
        - (logKappaMu - log(30))/0.25;
    grad(ix.a0) = sum(dEtaKappa) - (theta(ix.a0) - a0Mean);
    grad(ix.aTreatment) = X'*dEtaKappa - theta(ix.aTreatment);
    grad(ix.logSdA) = sdA*sum(dEtaKappa.*zA) - sdA^2 + 1;
    grad(ix.zA) = sdA*dEtaKappa - zA;
    grad(ix.b0) = sum(dEtaW) - (theta(ix.b0) - b0Mean);
    grad(ix.bTreatment) = X'*dEtaW - theta(ix.bTreatment);
    grad(ix.logSdB) = sdB*sum(dEtaW.*zB) - sdB^2 + 1;
    grad(ix.zB) = sdB*dEtaW - zB;
end
