function [draws, stats] = sampleNUTS(logPosterior, start, opts)
    % Draw from a posterior with the No-U-Turn Sampler (Hoffman & Gelman 2014),
    % with multinomial sampling of the trajectory (Betancourt 2017), as in Stan.
    % Needs no toolbox and runs in MATLAB and GNU Octave.
    %
    %  logPosterior  function handle, [lp, grad] = logPosterior(theta), for a
    %                column vector theta without bounds
    %  start         parameters x chains matrix of starting values
    %  opts          struct with the fields numWarmup, numSamples, targetAccept
    %                (default 0.8) and maxDepth (default 10). isDirection (default
    %                none) marks parameters whose posterior repeats every full
    %                turn, such as a mean direction with a uniform prior. Their
    %                draws can drift over many turns, and the sampler then
    %                estimates their variance within one turn
    %
    %  draws         numSamples x parameters x chains
    %  stats         struct: divergent and depth (numSamples x chains),
    %                accept (mean acceptance statistic), stepSize, seconds
    if ~isfield(opts, 'targetAccept'); opts.targetAccept = 0.8; end
    if ~isfield(opts, 'maxDepth'); opts.maxDepth = 10; end
    [nPar, numChains] = size(start);
    if ~isfield(opts, 'isDirection'); opts.isDirection = false(nPar, 1); end
    draws = zeros(opts.numSamples, nPar, numChains);
    stats.divergent = false(opts.numSamples, numChains);
    stats.depth = zeros(opts.numSamples, numChains);
    stats.accept = zeros(1, numChains);
    stats.stepSize = zeros(1, numChains);
    stats.seconds = zeros(1, numChains);
    for c = 1:numChains
        timer = tic;
        [draws(:, :, c), s] = sampleChain(logPosterior, start(:, c), opts);
        stats.divergent(:, c) = s.divergent;
        stats.depth(:, c) = s.depth;
        stats.accept(c) = s.accept;
        stats.stepSize(c) = s.stepSize;
        stats.seconds(c) = toc(timer);
        fprintf('Chain %d of %d: %.0f s, %d divergences\n', ...
            c, numChains, stats.seconds(c), sum(s.divergent));
    end
end

function [draws, stats] = sampleChain(f, q, opts)
    nPar = numel(q);
    draws = zeros(opts.numSamples, nPar);
    stats.divergent = false(opts.numSamples, 1);
    stats.depth = zeros(opts.numSamples, 1);
    [lp, g] = f(q);
    if ~isfinite(lp)
        error('The log posterior is not finite at the starting values.');
    end
    invMass = ones(nPar, 1); % estimated posterior variances
    step = findStepSize(f, q, lp, g, invMass);
    da = startDualAveraging(step);
    ends = adaptationWindows(opts.numWarmup);
    first = ends(1) + 1; % first iteration of the current window
    window = zeros(0, nPar);
    acceptSum = 0;
    for it = 1:(opts.numWarmup + opts.numSamples)
        [q, lp, g, accept, depth, divergent] = transition(f, q, lp, g, step, invMass, opts.maxDepth);
        if it <= opts.numWarmup
            da = updateDualAveraging(da, accept, opts.targetAccept);
            step = exp(da.logStep);
            if it >= first && it <= ends(end)
                window(end + 1, :) = q'; %#ok<AGROW>
                if any(it == ends(2:end))
                    turns = window(:, opts.isDirection);
                    window(:, opts.isDirection) = wrapPi(turns - circMean(turns));
                    n = size(window, 1); % shrink the variances slightly, as in Stan
                    invMass = (n/(n + 5))*var(window, 0, 1)' + 1e-3*(5/(n + 5));
                    window = zeros(0, nPar);
                    step = findStepSize(f, q, lp, g, invMass);
                    da = startDualAveraging(step);
                end
            end
            if it == opts.numWarmup
                step = exp(da.logStepMean);
            end
        else
            i = it - opts.numWarmup;
            draws(i, :) = q';
            stats.divergent(i) = divergent;
            stats.depth(i) = depth;
            acceptSum = acceptSum + accept;
        end
    end
    stats.accept = acceptSum/opts.numSamples;
    stats.stepSize = step;
end

function ends = adaptationWindows(numWarmup)
    % Last iterations of the first phase and of each window in which the
    % variances are estimated. The windows double in length, as in Stan.
    if numWarmup < 150
        first = floor(0.15*numWarmup); last = numWarmup - floor(0.1*numWarmup);
        ends = [first last];
        return
    end
    last = numWarmup - 50;
    ends = 75;
    len = 25;
    while ends(end) < last
        next = ends(end) + len;
        len = 2*len;
        if next + len > last; next = last; end
        ends(end + 1) = next; %#ok<AGROW>
    end
end

function da = startDualAveraging(step)
    da = struct('center', log(10*step), 'error', 0, 'count', 0, ...
        'logStep', log(step), 'logStepMean', 0);
end

function da = updateDualAveraging(da, accept, target)
    da.count = da.count + 1;
    w = 1/(da.count + 10);
    da.error = (1 - w)*da.error + w*(target - accept);
    da.logStep = da.center - da.error*sqrt(da.count)/0.05;
    w = da.count^(-0.75);
    da.logStepMean = w*da.logStep + (1 - w)*da.logStepMean;
end

function step = findStepSize(f, q, lp, g, invMass)
    % Double or halve the step size until one step is accepted with
    % probability near 0.8
    step = 0.1;
    direction = 0;
    for i = 1:50
        p = randn(size(q))./sqrt(invMass);
        [~, p1, lp1] = leapfrog(f, q, p, g, step, invMass);
        change = (lp1 - 0.5*sum(invMass.*p1.^2)) - (lp - 0.5*sum(invMass.*p.^2));
        if ~isfinite(change); change = -Inf; end
        d = 2*(change > log(0.8)) - 1;
        if direction == 0; direction = d; end
        if d ~= direction; break; end
        step = step*2^direction;
    end
end

function [q, p, lp, g] = leapfrog(f, q, p, g, step, invMass)
    p = p + 0.5*step*g;
    q = q + step*invMass.*p;
    [lp, g] = f(q);
    p = p + 0.5*step*g;
end

function [q, lp, g, accept, depth, divergent] = transition(f, q, lp, g, step, invMass, maxDepth)
    p = randn(size(q))./sqrt(invMass);
    H0 = lp - 0.5*sum(invMass.*p.^2);
    tree = leaf(q, p, lp, g, 0);
    back = tree.back; front = tree.front;
    rho = p; logWeight = 0;
    acceptSum = 0; numSteps = 0;
    divergent = false;
    depth = 0;
    while depth < maxDepth
        forward = rand < 0.5;
        if forward
            new = buildTree(f, front, step, invMass, depth, H0);
        else
            new = buildTree(f, back, -step, invMass, depth, H0);
        end
        depth = depth + 1;
        acceptSum = acceptSum + new.acceptSum;
        numSteps = numSteps + new.numSteps;
        divergent = new.divergent;
        if ~new.valid; break; end
        % Prefer the new half of the trajectory (biased progressive sampling)
        if log(rand) < new.logWeight - logWeight
            q = new.q; lp = new.lp; g = new.g;
        end
        logWeight = logAddExp(logWeight, new.logWeight);
        if forward
            turned = turnsBack(back, new, rho, invMass, front);
            front = new.front;
        else
            later = struct('back', back, 'front', front, 'rho', rho);
            turned = turnsBack(new.back, later, new.rho, invMass, new.front);
            back = new.back;
        end
        rho = rho + new.rho;
        if turned; break; end
    end
    accept = acceptSum/numSteps;
end

function tree = leaf(q, p, lp, g, logWeight)
    state = struct('q', q, 'p', p, 'g', g);
    tree = struct('back', state, 'front', state, 'rho', p, 'q', q, 'lp', lp, 'g', g, ...
        'logWeight', logWeight, 'acceptSum', 0, 'numSteps', 0, ...
        'valid', true, 'divergent', false);
end

function tree = buildTree(f, state, step, invMass, depth, H0)
    % 2^depth leapfrog steps from state, forward or backward in time.
    % back and front are the ends of the subtree in time order.
    if depth == 0
        [q, p, lp, g] = leapfrog(f, state.q, state.p, state.g, step, invMass);
        change = lp - 0.5*sum(invMass.*p.^2) - H0;
        if ~isfinite(change); change = -Inf; end
        tree = leaf(q, p, lp, g, change);
        tree.acceptSum = min(1, exp(change));
        tree.numSteps = 1;
        tree.divergent = change < -1000;
        tree.valid = ~tree.divergent;
        return
    end
    tree = buildTree(f, state, step, invMass, depth - 1, H0);
    if ~tree.valid; return; end
    if step > 0
        other = buildTree(f, tree.front, step, invMass, depth - 1, H0);
    else
        other = buildTree(f, tree.back, step, invMass, depth - 1, H0);
    end
    tree.acceptSum = tree.acceptSum + other.acceptSum;
    tree.numSteps = tree.numSteps + other.numSteps;
    if ~other.valid
        tree.valid = false;
        tree.divergent = other.divergent;
        return
    end
    logWeight = logAddExp(tree.logWeight, other.logWeight);
    if log(rand) < other.logWeight - logWeight
        tree.q = other.q; tree.lp = other.lp; tree.g = other.g;
    end
    tree.logWeight = logWeight;
    if step > 0
        turned = turnsBack(tree.back, other, tree.rho, invMass, tree.front);
        tree.front = other.front;
    else
        turned = turnsBack(other.back, tree, other.rho, invMass, other.front);
        tree.back = other.back;
    end
    tree.rho = tree.rho + other.rho;
    tree.valid = ~turned;
end

function turned = turnsBack(back, later, rhoEarlier, invMass, earlierFront)
    % Whether the trajectory, joined from an earlier half (from back to
    % earlierFront, with summed momentum rhoEarlier) and a later half, starts
    % to return. The checks across the join are those of Stan.
    turned = isTurning(back.p, later.front.p, rhoEarlier + later.rho, invMass) ...
        || isTurning(back.p, later.back.p, rhoEarlier + later.back.p, invMass) ...
        || isTurning(earlierFront.p, later.front.p, later.rho + earlierFront.p, invMass);
end

function t = isTurning(pBack, pFront, rho, invMass)
    v = invMass.*rho;
    t = sum(pBack.*v) <= 0 || sum(pFront.*v) <= 0;
end

function y = logAddExp(a, b)
    m = max(a, b);
    if m == -Inf; y = -Inf; return; end
    y = m + log1p(exp(-abs(a - b)));
end
