function covered = calibration(simulations)
    % How often do the 90% intervals of AnalyzeYourData.m hold the true value?
    % Each simulation draws all parameters from the priors of headingModel, then
    % headings of 8 individuals (10 with and 10 without the treatment), and fits
    % the model. If model and sampler are correct, 90% of the intervals hold the
    % true value, for every parameter.
    %
    %   covered = calibration(1:100);
    %
    % simulations are the seeds. One takes about a minute in GNU Octave. covered
    % is a logical matrix, simulations x parameters.
    addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'unwrap_functions'));
    names = {'b_beta0_Intercept', 'b_beta0_x', 'b_kappa_Intercept', 'b_kappa_x', ...
        'kappa_mu', 'kappa_mu_x', 'sd_ID__kappa_Intercept', 'sd_ID__kappa_x', ...
        'cor_ID__kappa_Intercept__kappa_x', 'b_betai_ID1', 'r_ID__kappa[1,x]'};
    covered = false(numel(simulations), numel(names));
    opts = struct('numChains', 2, 'numWarmup', 500, 'numSamples', 500, 'targetAccept', 0.95);
    for s = 1:numel(simulations)
        rng(simulations(s));
        [d, truth] = simulate(8, 10);
        fit = fitUnwrapModel(headingModel(d, 'both'), opts, sprintf('simulation %d', simulations(s)));
        for p = 1:numel(names)
            x = getDraw(fit, names{p});
            value = truth(p);
            if fit.isCirc(strcmp(fit.names, names{p}))
                x = unwrapCircular(x);
                value = wrapPi(value - mean(x)) + mean(x);
            end
            [low, high] = shortestInterval(x, 0.90);
            covered(s, p) = value >= low && value <= high;
        end
        fprintf('result %d%s\n', simulations(s), sprintf(' %d', covered(s, :)));
    end
    fprintf('\n%-34s %s\n', 'Parameter', 'Intervals with the true value');
    for p = 1:numel(names)
        fprintf('%-34s %.0f%%\n', names{p}, 100*mean(covered(:, p)));
    end
end

function [d, truth] = simulate(J, n)
    b0 = 2*pi*rand - pi; b0x = pi/2*randn;
    k0 = 3 + 3*randn; kx = 3*randn;
    skm = 3 + 3*randn; skmx = 3*randn;
    kappaMu = softplus(skm); kappaMuX = softplus(skm + skmx);
    sd = abs(randn(1, 2)./sqrt(sum(randn(3, 2).^2, 1)/3)); % half Student-t(3, 0, 1)
    rho = 2*rand - 1;
    bias = randomVonMises(kappaMu*ones(J, 1));
    biasX = randomVonMises(kappaMuX*ones(J, 1)); % with the treatment
    z = randn(J, 2);
    r = [sd(1)*z(:, 1), sd(2)*(rho*z(:, 1) + sqrt(1 - rho^2)*z(:, 2))];
    individual = repmat((1:J)', 2*n, 1);
    x = [zeros(J*n, 1); ones(J*n, 1)];
    mu = b0 + b0x*x + (1 - x).*bias(individual) + x.*biasX(individual);
    kappa = softplus(k0 + r(individual, 1) + x.*(kx + r(individual, 2)));
    d = struct('y', wrapPi(mu + randomVonMises(kappa)), 'individual', individual, 'treated', x);
    truth = [b0, b0x, k0, kx, kappaMu, kappaMuX, sd, rho, bias(1), r(1, 2)];
end

function x = randomVonMises(kappa)
    % One draw per concentration, by rejection from a wrapped Cauchy
    % distribution (Best & Fisher 1979)
    x = zeros(size(kappa));
    for i = 1:numel(kappa)
        k = kappa(i);
        if k < 1e-6; x(i) = 2*pi*rand - pi; continue; end
        tau = 1 + sqrt(1 + 4*k^2);
        rho = (tau - sqrt(2*tau))/(2*k);
        r = (1 + rho^2)/(2*rho);
        while true
            z = cos(pi*rand);
            f = (1 + r*z)/(r + z);
            c = k*(r - f);
            u = rand;
            if c*(2 - c) > u || log(c/u) + 1 >= c; break; end
        end
        x(i) = sign(rand - 0.5)*acos(max(-1, min(1, f)));
    end
end
