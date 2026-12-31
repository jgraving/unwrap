function [lp, grad, ll] = directionsLogPosterior(theta, d, K)
    % Log posterior and gradient of a model in which each individual has one
    % direction (K = 1) or switches between two (K = 2), as in the locust decision
    % example in Python. For K = 2, heading i of individual j follows
    %
    %  y ~ w(j)*vonMises(mu(j,1), kappa(j,1)) + (1 - w(j))*vonMises(mu(j,2), kappa(j,2))
    %  mu(j,k)     ~ vonMises(mu0(k), kappaMu(k))
    %  kappa(j,k)  = softplus(a0(k) + sdA(k)*z(j,k))
    %  logit(w(j)) = b0 + sdB*zB(j)
    %
    %  mu0(k) ~ uniform on the circle    kappaMu(k) ~ LogNormal(log(30), 0.3)
    %  a0(k) ~ Normal(inverse softplus of 2, 0.5)    sdA(k) ~ HalfNormal(1.5)
    %  b0 ~ Normal(0, 0.5)    sdB ~ HalfNormal(3)    z, zB ~ Normal(0, 1)
    %
    % For K = 1, w = 1. d has the fields of locustData. kappaMu, sdA and sdB are
    % sampled on the log scale (with their Jacobians). directionsParameters gives
    % the position of each parameter in theta. ll is the log likelihood of each
    % heading.
    %
    % The two directions have no order, so chains can have them the other way
    % around. Sort them in every draw before you summarise them (sortDirections).
    J = d.J; g = d.individual;
    ix = directionsParameters(J, K);
    theta = theta(:);
    direction = theta(ix.direction); z = theta(ix.z);
    if K == 1; direction = direction(:); z = z(:); end
    sdA = exp(theta(ix.logSdA(:)))';
    etaKappa = theta(ix.a0(:))' + z.*sdA;
    kappa = softplus(etaKappa);
    i0 = besseli(0, kappa, 1); % scaled by exp(-kappa)
    logWeight = zeros(J, 1);
    if K == 2
        zB = theta(ix.zB);
        sdB = exp(theta(ix.logSdB));
        etaW = theta(ix.b0) + sdB*zB;
        logWeight = [-softplus(-etaW), -softplus(etaW)];
    end

    % Likelihood: joint log density of each heading and component
    constant = logWeight - log(i0) - log(2*pi);
    delta = d.y - direction(g, :);
    k = kappa(g, :);
    joint = constant(g, :) + k.*(cos(delta) - 1);
    if K == 1
        ll = joint;
        p = ones(size(joint));
    else
        ll = max(joint, [], 2) + log1p(exp(-abs(joint(:, 1) - joint(:, 2))));
        p = exp(joint - ll); % probability of each component
    end

    % Priors
    kappaMu = exp(theta(ix.logKappaMu(:)))';
    offset = direction - theta(ix.mu0(:))';
    a0 = theta(ix.a0(:)) - log(expm1(2));
    logKappaMu = theta(ix.logKappaMu(:)) - log(30);
    lp = sum(ll) + sum(sum(kappaMu.*cos(offset))) - J*sum(logBesselI0(kappaMu)) ...
        - 0.5*sum(logKappaMu.^2)/0.3^2 - 0.5*sum(a0.^2)/0.5^2 - 0.5*sum(z(:).^2) ...
        - 0.5*sum(sdA.^2)/1.5^2 + sum(theta(ix.logSdA(:)));

    % Gradient
    [dDirection, dKappa] = deal(zeros(J, K));
    for c = 1:K
        dDirection(:, c) = accumarray(g, p(:, c).*k(:, c).*sin(delta(:, c)), [J 1]);
        dKappa(:, c) = accumarray(g, p(:, c).*cos(delta(:, c)), [J 1]) ...
            - accumarray(g, p(:, c), [J 1]).*besseli(1, kappa(:, c), 1)./i0(:, c);
    end
    dEta = dKappa.*logistic(etaKappa);
    dOffset = -kappaMu.*sin(offset);
    grad = zeros(ix.total, 1);
    grad(ix.direction(:)) = dDirection(:) + dOffset(:);
    grad(ix.mu0(:)) = -sum(dOffset, 1)';
    grad(ix.logKappaMu(:)) = (kappaMu.*(sum(cos(offset), 1) - J*A1(kappaMu)))' - logKappaMu/0.3^2;
    grad(ix.a0(:)) = sum(dEta, 1)' - a0/0.5^2;
    grad(ix.logSdA(:)) = (sum(dEta.*z, 1).*sdA - sdA.^2/1.5^2)' + 1;
    dZ = dEta.*sdA - z;
    grad(ix.z(:)) = dZ(:);
    if K == 2
        b0 = theta(ix.b0);
        lp = lp - 0.5*b0^2/0.5^2 - 0.5*sum(zB.^2) - 0.5*sdB^2/3^2 + theta(ix.logSdB);
        dW = accumarray(g, p(:, 1), [J 1]) - accumarray(g, 1, [J 1]).*logistic(etaW);
        grad(ix.b0) = sum(dW) - b0/0.5^2;
        grad(ix.logSdB) = sdB*sum(dW.*zB) - sdB^2/3^2 + 1;
        grad(ix.zB) = sdB*dW - zB;
    end
end
