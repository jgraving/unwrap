function runTests
    % Tests of the functions in unwrap_functions/, in MATLAB or GNU Octave:
    %
    %   run Matlab/tests/runTests.m
    %
    % An error at the end names the tests that failed. The reference values of the
    % diagnostics are from ArviZ 1.4.0 and unwrap.diagnostics, for the draws in
    % chains.csv.
    folder = fileparts(mfilename('fullpath'));
    addpath(fullfile(folder, '..', 'unwrap_functions'));
    data = fullfile(folder, '..', 'circular_datasets');
    tests = {
        'gradients of makeModel models', @() testModelGradients(data)
        'gradients of the example models', @() testExampleGradients(data)
        'a rotation of the headings changes nothing', @() testRotation(data)
        'log posterior of the starter model', @() testModelDensity(data)
        'log density of the von Mises mixture', @testMixtureDensity
        'sampleNUTS finds a known posterior', @testSampler
        'sampleNUTS with a direction that drifts over many turns', @testDrift
        'every kind of model can be fitted', @() testFits(data)
        'R-hat and ESS equal those of ArviZ', @() testDiagnostics(folder)
        'leave-one-out equals that of ArviZ', @() testLoo(folder)
        'intervals and quantiles', @testIntervals
        'reading a table of headings', @testReading
        'classical tests equal those of CircStat and Python', @() testClassical(folder)
        'mixture of two directions', @testTwoDirections};
    failed = {};
    for i = 1:size(tests, 1)
        try
            feval(tests{i, 2});
            fprintf('passed  %s\n', tests{i, 1});
        catch problem
            fprintf('FAILED  %s\n        %s\n', tests{i, 1}, problem.message);
            failed{end + 1} = tests{i, 1}; %#ok<AGROW>
        end
    end
    if ~isempty(failed); error('Failed: %s', strjoin(failed, ', ')); end
end

function testModelGradients(data)
    d = readHeadings(data);
    oneEach = d; oneEach.individual = [];
    for effect = {'both', 'direction', 'concentration', 'none'}
        for headings = {d, oneEach}
            checkModelGradient(headingModel(headings{1}, effect{1}));
        end
    end
    % The default priors, and individual directions without a population
    checkModelGradient(makeIndividualModel(d.y, d.individual, 'x', d.treated, ...
        'muTreatment', true, 'kappaTreatment', true, 'beta0Prior', [1 0 5; 1 0 2], ...
        'kappaPrior', [3 3; 0 3], 'sdScale', [3 3]));
    checkModelGradient(makeIndividualModel(d.y, d.individual, 'beta0Prior', [], ...
        'betaiKappa', 1e-16));
end

function checkModelGradient(m)
    m = indexModel(m);
    theta = randomValues(m.nPar);
    checkGradient(@(t) unwrapLogPosterior(t, m), theta);
    same(sum(unwrapLogLik(theta, m)), pointwiseSum(theta, m), 1e-10);
end

function total = pointwiseSum(theta, m)
    total = sum(pointwiseLogLik(theta', m));
end

function testExampleGradients(data)
    d = batData(fullfile(data, 'bat_homing_steps.csv'));
    ix = batParameters(d.J);
    checkGradient(@(t) batLogPosterior(t, d), randomValues(ix.total));

    J = 4; n = 40;
    beetles = struct('y', randomValues(n), 'individual', mod((1:n)', J) + 1, ...
        'light', double((1:n)' > n/2), 'J', J);
    ix = beetleParameters(J);
    checkGradient(@(t) beetleLogPosterior(t, beetles), randomValues(ix.total));

    checkGradient(@(t) periwinkleLogPosterior(t, randomValues(n), linspace(-1, 1, n)'), ...
        [0.5; -0.3; 0.8]);
end

function testRotation(data)
    d = readHeadings(data);
    m = indexModel(headingModel(d, 'both'));
    theta = randomValues(m.nPar);
    rotated = d; rotated.y = wrapPi(d.y + 2.5);
    thetaRotated = theta;
    thetaRotated(m.iMu(1)) = theta(m.iMu(1)) + 2.5;
    same(unwrapLogPosterior(theta, m), ...
        unwrapLogPosterior(thetaRotated, indexModel(headingModel(rotated, 'both'))), 1e-9);
end

function testModelDensity(data)
    % The log posterior of AnalyzeYourData.m against a direct calculation. Both
    % may differ by a constant, which cancels between two parameter vectors.
    d = readHeadings(data);
    m = indexModel(headingModel(d, 'both'));
    a = randomValues(m.nPar);
    b = 0.7*flipud(a);
    same(unwrapLogPosterior(a, m) - unwrapLogPosterior(b, m), ...
        directModel(a, m, d) - directModel(b, m, d), 1e-8);
end

function total = directModel(theta, m, d)
    J = 5;
    normal = @(x, center, sd) sum(-0.5*((x - center)/sd).^2);
    vonMises = @(x, center, kappa) kappa.*cos(x - center) - log(2*pi*besseli(0, kappa));
    b0 = theta(m.iMu(1)); b0x = theta(m.iMu(2));
    k0 = theta(m.iK(1)); kx = theta(m.iK(2));
    bias = theta(m.iB(1:J)); biasX = theta(m.iB(J + 1:end));
    softKappaMu = theta(m.iSkm);
    z = reshape(theta(m.iZ), J, 2);
    sd = exp(theta(m.iSd));
    rho = tanh(theta(m.iCor));
    total = normal(b0x, 0, pi/2) + normal(k0, 3, 3) + normal(kx, 0, 3) ...
        + normal(softKappaMu(1), 3, 3) + normal(softKappaMu(2), 0, 3) + normal(z(:), 0, 1);
    total = total + sum(vonMises(bias, 0, log(1 + exp(softKappaMu(1))))) ...
        + sum(vonMises(bias + biasX, 0, log(1 + exp(sum(softKappaMu)))));
    % half Student-t(3, 0, 1) for sd = exp(theta), uniform rho = tanh(theta)
    total = total + sum(-2*log(1 + sd.^2/3) + log(sd)) + log(1 - rho^2);
    for i = 1:numel(d.y)
        j = d.individual(i); x = d.treated(i);
        r = sd(1)*z(j, 1);
        rx = sd(2)*(rho*z(j, 1) + sqrt(1 - rho^2)*z(j, 2));
        kappa = log(1 + exp(k0 + r + x*(kx + rx)));
        total = total + vonMises(d.y(i), b0 + bias(j) + x*(b0x + biasX(j)), kappa);
    end
end

function testMixtureDensity
    % The likelihood of the bat model against a direct calculation
    d = struct('y', [0.3; -2; 1; 3], 'bat', [1; 1; 2; 2], 'J', 2, 'treatment', [1; 3]);
    ix = batParameters(2);
    a = randomValues(ix.total);
    b = d; b.y = d.y + [0; 0.4; 0; -0.7]; % the priors cancel in the difference
    same(batLogPosterior(a, d) - batLogPosterior(a, b), direct(a, d, ix) - direct(a, b, ix), 1e-10);
end

function total = direct(theta, d, ix)
    total = 0;
    for i = 1:numel(d.y)
        j = d.bat(i);
        eta = theta(ix.a0) + exp(theta(ix.logSdA))*theta(ix.zA(j));
        etaW = theta(ix.b0) + exp(theta(ix.logSdB))*theta(ix.zB(j));
        if d.treatment(j) > 1
            eta = eta + theta(ix.aTreatment(d.treatment(j) - 1));
            etaW = etaW + theta(ix.bTreatment(d.treatment(j) - 1));
        end
        kappa = log(1 + exp(eta)); w = 1/(1 + exp(-etaW));
        total = total + log(w*exp(kappa*cos(d.y(i) - theta(ix.direction(j)))) ...
            /(2*pi*besseli(0, kappa)) + (1 - w)/(2*pi));
    end
end

function testSampler
    % Two correlated Normal parameters with different scales
    rng(1);
    covariance = [1 1.2; 1.2 4]; center = [2; -1];
    precision = inv(covariance);
    opts = struct('numWarmup', 500, 'numSamples', 1500);
    [draws, stats] = sampleNUTS(@(t) normalDensity(t, center, precision), [0 1; 0 1], opts);
    pooled = [draws(:, :, 1); draws(:, :, 2)];
    same(mean(pooled)', center, 0.25);
    same(cov(pooled), covariance, 0.6);
    assert(~any(stats.divergent(:)), 'divergences');
    assert(rankRhat(squeeze(draws(:, 1, :))) < 1.02, 'the chains differ');
end

function testDrift
    % A weakly concentrated direction (von Mises with concentration 1) drifts over
    % many turns, which must not make the steps of the sampler small. Without
    % isDirection, the step size is below 0.02 here.
    rng(1);
    opts = struct('numWarmup', 600, 'numSamples', 1000, 'maxDepth', 6, 'isDirection', [true; false]);
    [draws, stats] = sampleNUTS(@weakDirection, [0; 0], opts);
    assert(stats.stepSize > 0.3, 'the steps are too small');
    same(std(draws(:, 2)), 0.1, 0.02);
    same(mean(cos(draws(:, 1))), A1(1), 0.12);
end

function [lp, grad] = weakDirection(theta)
    lp = cos(theta(1)) - 50*theta(2)^2;
    grad = [-sin(theta(1)); -100*theta(2)];
end

function [lp, grad] = normalDensity(theta, center, precision)
    grad = -precision*(theta - center);
    lp = 0.5*grad'*(theta - center);
end

function testFits(data)
    % Very short chains, to see that fitUnwrapModel and looUnwrap run
    d = readHeadings(data);
    oneEach = d; oneEach.individual = [];
    models = {headingModel(d, 'both'), headingModel(oneEach, 'both'), ...
        makeIndividualModel(d.y, d.individual, 'beta0Prior', [], 'betaiKappa', 1e-16)};
    opts = struct('numChains', 2, 'numWarmup', 20, 'numSamples', 20, 'targetAccept', 0.8, ...
        'maxDepth', 4, 'reloo', false);
    state = warning('off', 'all');
    restore = onCleanup(@() warning(state));
    for i = 1:numel(models)
        fit = fitUnwrapModel(models{i}, opts, 'test');
        assert(isequal(size(fit.draws), [40, numel(fit.names)]), 'names and draws differ');
        assert(isfinite(getfield(looUnwrap(fit, opts), 'elpd')), 'no ELPD'); %#ok<GFLD>
    end
end

function testDiagnostics(folder)
    x = readChains(folder);
    % ArviZ breaks a tie between two ranks differently, so R-hat differs slightly
    same(rankRhat(x), 1.0362603576474632, 1e-5);
    same(effectiveSampleSize(x, 'bulk'), 128.31823892755878, 1e-6);
    same(effectiveSampleSize(x, 'tail'), 453.51043338820097, 1e-6);
    same(effectiveSampleSize(x, 'mean'), 125.71002126695018, 1e-6);
    angles = wrapPi(x + 3);
    same(circularRhat(angles), 1.016807962807475, 1e-5);
    same(circularESS(angles), 223.56353528596796, 1e-6);
    same(circularRhat(angles), circularRhat(angles + 2*pi*[0 1 -2 3]), 1e-5); % full turns
end

function testLoo(folder)
    % 400 draws: ArviZ and the R package loo round the size of the smoothed tail
    % differently, except where 3*sqrt(draws) is a whole number
    x = readChains(folder);
    x = 0.3*reshape(x(1:100, :), [], 1);
    y = [-1 0 2 4.5];
    [elpd, k] = psisLoo(-0.5*(y - x).^2 - 0.5*log(2*pi));
    same(elpd, [-1.539009928762927; -0.985032476676369; -3.2909852983757046; -12.442489443416907], 1e-6);
    same(k, [0.5485219097769466; 0.42701210203426165; 0.44827107214986844; 0.7432693644688617], 1e-6);
end

function testIntervals
    x = (1:100)';
    [low, high] = shortestInterval([x; 1000], 0.9);
    assert(high - low <= 91 && high <= 100, 'the interval is not the shortest');
    same(drawQuantiles(x, [0.025 0.5 0.975]), [3 50.5 98], 1e-12);
    same(drawQuantiles([x 2*x], 0.5), [50.5 101], 1e-12);
    same(circMean([3; -3]), pi, 1e-12);
    same(max(unwrapCircular([3; -3])) - min(unwrapCircular([3; -3])), 2*pi - 6, 1e-12);
end

function testReading
    file = [tempname '.csv'];
    removeFile = onCleanup(@() delete(file));
    writeText(file, sprintf(['heading,"animal, id",group\r\n90,a,control\r\n-90,a,"dark, cold"\r\n' ...
        'NA,b,control\r\n450,b,control\r\n180,b,"dark, cold"\r\n']));
    columns = struct('heading', 'heading', 'individual', 'animal__id', ...
        'treatment', 'group', 'control', 'control');
    d = headingData(file, columns, 'degrees');
    same(cos(d.y - [90; -90; 90; 180]*pi/180), ones(4, 1), 1e-12);
    assert(isequal(d.individual, [1; 1; 2; 2]), 'wrong individuals');
    assert(isequal(d.treated, [0; 1; 0; 1]), 'wrong treatments');
    assert(isequal(d.conditionNames, {'control', 'dark, cold'}), 'wrong names');
    mustFail(@() headingData(file, columns, 'radians'), 'degrees');
    columns.control = 'light';
    mustFail(@() headingData(file, columns, 'degrees'), 'dark, cold');
    columns.heading = 'angle';
    mustFail(@() headingData(file, columns, 'degrees'), 'no column angle');
end

function testClassical(folder)
    % Reference values from notebooks/classical_tests/classical.py, which
    % tests/test_classical_tests.py compares with the formulas of CircStat
    raw = readData(fullfile(folder, '..', '..', 'notebooks', 'classical_tests', 'headings.csv'));
    get = @(name, example) raw.(name)(strcmp(raw.example, example));
    y = get('heading', 'one_group');
    check(@() rayleighTest(y), [10.225721, 1.5714891e-05]);
    y = get('heading', 'expected_direction');
    check(@() vTest(y, 0), [0.5830162, 3.1505749e-06]);
    [m, low, high] = meanDirectionInterval(y);
    same([m low high], [0.68331408 0.43891112 0.92771705], 1e-6);
    y = get('heading', 'two_concentrations'); g = get('group', 'two_concentrations');
    a = y(g == 0); b = y(g == 1);
    check(@() watsonWilliamsTest(a, b), [1.9609392, 0.16673992]);
    check(@() wallraffTest(a, b), [7.1608743, 0.0074510869]);
    check(@() watsonU2Test(a, b), [0.1847037, 0.052194635]);
    y = get('heading', 'repeated_headings');
    vectors = accumarray(get('individual', 'repeated_headings'), exp(1i*y), [], @mean);
    check(@() hotellingTest(vectors), [225.0008, 4.8551573e-09]);
    check(@() circularLinearCorrelation(get('heading', 'continuous_predictor'), ...
        get('x', 'continuous_predictor')), [0.73382332, 2.1022165e-05]);
    check(@() circularCircularCorrelation(get('heading', 'second_direction'), ...
        get('x', 'second_direction')), [0.70031551, 3.3712689e-06]);
    [U, p] = raoSpacingTest(get('heading', 'opposite_directions'), 1000);
    same(U, 209.7802, 1e-4);
    assert(p < 0.01, 'wrong p-value');
end

function check(test, reference)
    [statistic, p] = test();
    same([statistic p], reference, 1e-4);
    same(log(p), log(reference(2)), 1e-4);
end

function testTwoDirections
    y = [0.5; 0.9; -2.4; 2.8];
    theta = randomValues(5);
    checkGradient(@(t) mixtureLogPosterior(t, y), theta);
    kappa = log(1 + exp(theta(3:4))); w = 1/(1 + exp(-theta(5)));
    vonMises = @(k) exp(kappa(k)*cos(y - theta(k)))/(2*pi*besseli(0, kappa(k)));
    same(mixtureLogLik(theta', y)', log(w*vonMises(1) + (1 - w)*vonMises(2)), 1e-10);
    same(sectorProbability([0; 1], [2; 1e-12], pi/4), [0.67384498; 0.25], 1e-6);
    same(sectorProbability(1, 2, pi), 1, 1e-8);
end

%% Helpers
function d = readHeadings(data)
    d = readData(fullfile(data, 'hd.csv'));
    d = struct('y', d.y, 'individual', d.ID, 'treated', d.x);
end

function x = readChains(folder)
    raw = readData(fullfile(folder, 'chains.csv'));
    x = [raw.chain1 raw.chain2 raw.chain3 raw.chain4];
end

function x = randomValues(n)
    % Fixed values between -1 and 1 that look random
    x = 2*mod((1:n)'*0.6180339887, 1) - 1;
end

function writeText(file, str)
    id = fopen(file, 'w');
    fwrite(id, str);
    fclose(id);
end

function checkGradient(f, theta)
    [~, grad] = f(theta);
    numeric = zeros(size(theta));
    h = 1e-5;
    for i = 1:numel(theta)
        step = zeros(size(theta)); step(i) = h;
        numeric(i) = (f(theta + step) - f(theta - step))/(2*h);
    end
    same(grad, numeric, 1e-6*max(1, max(abs(grad))));
end

function same(x, y, tolerance)
    if ~isequal(size(x), size(y))
        error('the sizes differ: %s and %s', mat2str(size(x)), mat2str(size(y)));
    end
    difference = max(abs(x(:) - y(:)));
    if ~(difference <= tolerance)
        error('the largest difference is %g, above %g', difference, tolerance);
    end
end

function mustFail(f, words)
    try
        f();
    catch problem
        if isempty(strfind(problem.message, words)) %#ok<STREMP>
            error('unexpected message: %s', problem.message);
        end
        return
    end
    error('there was no error about "%s"', words);
end
