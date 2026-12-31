function y = randVonMises(mu, kappa)
    % Random angles from von Mises distributions with mean directions mu and
    % concentrations kappa, between -pi and pi. mu and kappa have the same size, or
    % one of them is a single number. Uses the rejection method of Best and Fisher
    % (1979, https://doi.org/10.2307/2346732).
    y = zeros(size(mu + kappa));
    mu = mu + y; kappa = kappa + y;
    % A von Mises distribution is uniform for a tiny kappa, Normal for a huge one
    tiny = kappa < 1e-6;
    huge = kappa > 1e6;
    y(tiny) = -pi + 2*pi*rand(sum(tiny(:)), 1);
    y(huge) = randn(sum(huge(:)), 1)./sqrt(kappa(huge));
    left = find(~tiny & ~huge);
    tau = 1 + sqrt(1 + 4*kappa(left).^2);
    rho = (tau - sqrt(2*tau))./(2*kappa(left));
    r = (1 + rho.^2)./(2*rho);
    r(kappa(left) < 1e-3) = 1./kappa(left(kappa(left) < 1e-3)); % avoids 0/0
    r = r(:);
    while ~isempty(left)
        k = kappa(left); k = k(:);
        z = cos(pi*rand(numel(left), 1));
        f = (1 + r.*z)./(r + z);
        c = k.*(r - f);
        u = rand(numel(left), 1);
        accepted = c.*(2 - c) > u | log(c./u) + 1 >= c;
        side = sign(rand(numel(left), 1) - 0.5);
        y(left(accepted)) = side(accepted).*acos(max(-1, min(1, f(accepted))));
        left = left(~accepted);
        r = r(~accepted);
    end
    y = wrapPi(y + mu);
end
