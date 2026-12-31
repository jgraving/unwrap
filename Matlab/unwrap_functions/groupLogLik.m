function LL = groupLogLik(th, m)
    % Log likelihood of all headings of each individual together, for each draw,
    % if the individual were new: its own direction and concentration are
    % integrated out over the population. th is draws x parameters (the field
    % pooled of a fit), and m the model of the fit. LL is draws x individuals.
    %
    % For given concentrations, the integral over a direction has a formula. The
    % integral over the individual effects on the concentration is a sum over a
    % grid of their standardised values from -8 to 8, whose step is halved until
    % the result changes by less than 0.01.
    if isempty(m.groups); error('The model has no individuals.'); end
    cells = headingCells(m);
    J = size(m.groups(1).A, 1);
    LL = zeros(size(th, 1), J);
    unfinished = 0;
    for j = 1:J
        own = find(cells.individual == j);
        if isempty(own); continue; end
        if m.R == 0
            LL(:, j) = onGrid(th, m, cells, own, 0, 0);
            continue
        end
        step = 1;
        left = (1:size(th, 1))';
        LL(:, j) = inChunks(th, m, cells, own, step);
        while ~isempty(left) && step > 1/64
            step = step/2;
            finer = inChunks(th(left, :), m, cells, own, step);
            change = abs(finer - LL(left, j));
            LL(left, j) = finer;
            left = left(change > 0.01);
        end
        unfinished = max(unfinished, numel(left));
    end
    if unfinished > 0
        warning('The integral over the individual effects is less exact for up to %d draws.', unfinished);
    end
end

function ll = inChunks(th, m, cells, own, step)
    z = -8:step:8;
    [z1, z2] = deal(z, 0);
    if m.R == 2
        [z1, z2] = meshgrid(z, z);
        near = z1.^2 + z2.^2 <= 64;
        z1 = z1(near)'; z2 = z2(near)';
    end
    logWeight = -0.5*(z1.^2 + z2.^2) + m.R*(log(step) - 0.5*log(2*pi));
    chunk = max(1, floor(1e6/numel(z1)));
    ll = zeros(size(th, 1), 1);
    for from = 1:chunk:numel(ll)
        rows = from:min(numel(ll), from + chunk - 1);
        values = onGrid(th(rows, :), m, cells, own, z1, z2) + logWeight;
        top = max(values, [], 2);
        ll(rows) = top + log(sum(exp(values - top), 2));
    end
end

function ll = onGrid(th, m, cells, own, z1, z2)
    % Draws x grid points: log likelihood for the standardised effects z1 and z2
    % on the concentration, with the individual directions integrated out
    shape = [size(th, 1), numel(z1)];
    ll = zeros(shape);
    effect = {0, 0};
    if m.R > 0
        sd = exp(th(:, m.iSd));
        effect{1} = sd(:, 1).*z1;
        if m.R == 2
            rho = tanh(th(:, m.iCor));
            effect{2} = sd(:, 2).*(rho.*z1 + sqrt(1 - rho.^2).*z2);
        end
    end
    directions = [cells.offsetGroup(own), cells.offsetRow(own)];
    [offsets, ~, ofCell] = unique(directions, 'rows');
    for o = 1:size(offsets, 1)
        % Resultant vector of the headings, relative to the population direction,
        % weighted by the concentrations
        kappaMu = 0;
        if offsets(o, 1) > 0
            kappaMu = offsetConcentration(th, m, offsets(o, 1));
        end
        x = kappaMu + zeros(shape); y = zeros(shape);
        for c = own(ofCell == o)'
            i = cells.first(c);
            etaK = th(:, m.iK)*m.Xk(i, :)' + zeros(shape);
            for r = 1:m.R; etaK = etaK + m.Zr(i, r)*effect{r}; end
            kappa = softplus(etaK);
            mu = th(:, m.iMu)*m.Xmu(i, :)';
            x = x + kappa.*(cells.C(c)*cos(mu) + cells.S(c)*sin(mu));
            y = y + kappa.*(cells.S(c)*cos(mu) - cells.C(c)*sin(mu));
            ll = ll - cells.n(c)*(log(2*pi) + logBesselI0(kappa));
        end
        if offsets(o, 1) > 0
            ll = ll + logBesselI0(sqrt(x.^2 + y.^2)) - logBesselI0(kappaMu);
        else
            ll = ll + x; % the population direction itself
        end
    end
end
