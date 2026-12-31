function p = sectorProbability(mu, kappa, halfWidth)
    % Probability that a heading lies within halfWidth (radians) of the direction 0,
    % for von Mises headings with the mean directions mu and concentrations kappa
    % (draws). As sector_probability in Python and R.
    n = 401; % Simpson's rule
    offsets = linspace(-halfWidth, halfWidth, n);
    weights = 2*ones(1, n); weights(2:2:end - 1) = 4; weights([1 end]) = 1;
    density = exp(kappa(:).*cos(offsets - mu(:)) - log(2*pi) - logBesselI0(kappa(:)));
    p = density*weights'*(offsets(2) - offsets(1))/3;
end
