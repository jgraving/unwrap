function m = makeIndividualModel(y, ID, varargin)
    % Hierarchical model: mu = beta0 + betai, kappa with individual effects
    p = struct('x', zeros(numel(y), 1), 'muTreatment', false, 'kappaTreatment', false, ...
        'beta0Prior', [1 0 3*pi/2], 'kappaPrior', [3 3], 'sdScale', 0.5, ...
        'betaiKappa', NaN, ... % NaN: estimate kappa_mu
        'kappaMuPrior', [3 log(15) 0.6; 1 0 1.0]); % [3 a b]: LogNormal(a, b) on kappa_mu,
        % [1 a b]: Normal(a, b) before the softplus. Second row: effect of x
    for i = 1:2:numel(varargin)
        p.(varargin{i}) = varargin{i + 1};
    end
    N = numel(y);
    x = p.x(:);
    [~, ~, g] = unique(ID);
    J = max(g);
    D = full(sparse(1:N, g, 1, N, J)); % individual indicators
    idNames = numberedNames('b_betai_ID%d', J);
    % population mean direction (beta0)
    if isempty(p.beta0Prior)
        Xmu = zeros(N, 0); muNames = {}; % beta0 ~ 0
    elseif p.muTreatment
        Xmu = [ones(N, 1) x]; muNames = {'b_beta0_Intercept', 'b_beta0_x'};
    else
        Xmu = ones(N, 1); muNames = {'b_beta0_Intercept'};
    end
    % individual biases (betai) and their von Mises priors
    if p.muTreatment
        Zb = [D D.*x];
        bNames = [idNames, numberedNames('b_betai_ID%d:x', J)];
        groups = struct('A', {[eye(J) zeros(J)], [eye(J) eye(J)]}, ...
            'kappaFixed', {NaN, NaN}, 'skmCoef', {[1 0], [1 1]}, ...
            'name', {'kappa_mu', 'kappa_mu_x'});
        skmPrior = p.kappaMuPrior;
        skmNames = {'softkappamu', 'softkappamux'};
    else
        Zb = D; bNames = idNames;
        if isnan(p.betaiKappa)
            groups = struct('A', eye(J), 'kappaFixed', NaN, 'skmCoef', 1, 'name', 'kappa_mu');
            skmPrior = p.kappaMuPrior(1, :); skmNames = {'softkappamu'};
        else
            groups = struct('A', eye(J), 'kappaFixed', p.betaiKappa, 'skmCoef', zeros(1, 0), ...
                'name', '');
            skmPrior = zeros(0, 3); skmNames = {};
        end
    end
    % Sample the direction of each individual in each condition, not its bias:
    % the data determine these directions, while the biases and the population
    % direction can change together
    bFromC = eye(size(Zb, 2)); bFromMu = zeros(size(Zb, 2), size(Xmu, 2));
    if p.muTreatment
        bFromC = [eye(J) zeros(J); -eye(J) eye(J)];
        bFromMu = -[ones(J, 1) zeros(J, 1); zeros(J, 1) ones(J, 1)];
    elseif ~isempty(Xmu)
        bFromMu = -ones(J, 1);
    end
    % concentration (kappa): no centring of x, so the intercept is the control
    if p.kappaTreatment
        Xk = [ones(N, 1) x]; kNames = {'b_kappa_Intercept', 'b_kappa_x'};
        Zr = [ones(N, 1) x]; reNames = {'Intercept', 'x'};
    else
        Xk = ones(N, 1); kNames = {'b_kappa_Intercept'};
        Zr = ones(N, 1); reNames = {'Intercept'};
    end
    m = makeModel(y, 'Xmu', Xmu, 'muNames', muNames, 'muPrior', p.beta0Prior, ...
        'Xk', Xk, 'kNames', kNames, 'kPrior', p.kappaPrior, ...
        'Zb', Zb, 'bNames', bNames, 'groups', groups, ...
        'bFromC', bFromC, 'bFromMu', bFromMu, ...
        'skmPrior', skmPrior, 'skmNames', skmNames, ...
        'g', g, 'Zr', Zr, 'reNames', reNames, 'sdScale', p.sdScale(:));
end
