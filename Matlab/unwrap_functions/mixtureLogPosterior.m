function [lp, grad] = mixtureLogPosterior(theta, y)
    % Log posterior and gradient of a mixture of two von Mises distributions:
    %
    %  y ~ w*vonMises(mu1, kappa1) + (1 - w)*vonMises(mu2, kappa2)
    %  theta = [mu1; mu2; a1; a2; b],  kappa = softplus(a),  logit(w) = b
    %
    %  mu1, mu2 ~ uniform on the circle    a1, a2 ~ Normal(3, 3)    b ~ Normal(0, 1)
    a = theta(3:4); b = theta(5);
    [total, parts] = mixtureLogLik(theta', y);
    p = exp(parts(:, 1) - total'); % probability that a heading is of component 1
    share = [p, 1 - p];
    delta = y(:) - theta(1:2)';
    kappa = softplus(a);
    lp = sum(total) - 0.5*sum(((a - 3)/3).^2) - 0.5*b^2;
    grad = [kappa.*sum(share.*sin(delta), 1)'
        sum(share.*(cos(delta) - A1(kappa)'), 1)'.*logistic(a) - (a - 3)/9
        sum(p - logistic(b)) - b];
end
