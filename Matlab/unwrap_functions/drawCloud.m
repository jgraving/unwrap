function drawCloud(ax, mu, kappa)
    % Posterior distribution of mean vectors as a cloud of draws
    idx = randperm(numel(mu), min(1000, numel(mu)));
    rho = A1(kappa(idx));
    plot(ax, rho.*sin(mu(idx)), rho.*cos(mu(idx)), '.', 'Color', [0.96 0.72 0.68], ...
        'MarkerSize', 3);
end
