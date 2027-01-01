%% ClassicalTests.m
% The common circular tests, each with a small simulated experiment and the
% model that answers the same question:
%
%  1 Are the headings directed?                       Rayleigh test
%  2 Do they point in an expected direction?          V test
%  3 Do two groups differ in direction?               Watson-Williams test
%  4 Do two groups differ in concentration?           Wallraff test
%  5 Does a treatment cause each individual to rotate? tests on the rotations
%  6 Do individuals agree on a direction?             second-order tests
%  7 Does the heading change with a number?           circular-linear correlation
%  8 Does the heading follow another direction?       circular-circular correlation
%  9 Is there more than one direction?                Rao's spacing test
%
% The tests are functions of their own in unwrap_functions, so you do not need
% CircStat. The headings are the ones of the Python and R versions, which explain
% every example:
% https://circularstats.org/unwrap/notebooks/classical_tests/
%
% To analyze your own headings, use AnalyzeYourData.m.
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer).
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs
%  saveFigures = true;   write classical_tests.png and .pdf to
%                        Matlab/figures_circular

if ~exist('quickTest', 'var'); quickTest = false; end
if ~exist('saveFigures', 'var'); saveFigures = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data and settings
% One row per heading, in radians. The column example says which experiment it
% belongs to.
data = readData(fullfile(scriptDir, '..', 'notebooks', 'classical_tests', 'headings.csv'));
headings = @(example) data.heading(strcmp(data.example, example));
column = @(name, example) data.(name)(strcmp(data.example, example));
rad = pi/180;

opts = struct('numChains', 4, 'numWarmup', 1000, 'numSamples', 1000, ...
    'targetAccept', 0.95, 'reloo', false, 'maxRefits', 0);
if quickTest
    opts.numChains = 2; opts.numWarmup = 100; opts.numSamples = 100;
end
rng(42);

% headingModel lists the priors of the models with one or two groups. This is the
% input for headings without groups and with one heading per individual.
oneGroup = @(y) struct('y', y, 'individual', [], 'treated', [], 'conditionNames', {{''}});
uniformElpd = @(y) -numel(y)*log(2*pi); % score of a model with uniform headings
results = cell(1, 9); % for the figure

%% 1 Are the headings directed?
% 30 headings, mean direction 60 degrees, concentration 1.5
fprintf('\n=== 1 Are the headings directed?\n');
y = headings('one_group');
[z, p] = rayleighTest(y);
printTests({'Rayleigh test', z, p});

d = oneGroup(y);
opts.startMu = circMean(y);
fit = fitUnwrapModel(headingModel(d, 'none'), opts, 'one group');
post = headingEstimates(fit, d);
lo = looUnwrap(fit, opts);
fprintf('ELPD: %.1f higher than for uniform headings\n', lo.elpd - uniformElpd(y));
results{1} = {y, struct('mu', post.mu, 'kappa', post.kappa, 'truth', 60*rad), 'One group'};

%% 2 Do the headings point in an expected direction?
% 30 headings, mean direction 35 degrees from a goal at 0, concentration 2. The
% V test rejects uniform headings. It does not show that the mean direction is
% the goal.
fprintf('\n=== 2 Do the headings point in an expected direction?\n');
y = headings('expected_direction');
goal = 0;
[V, p] = vTest(y, goal);
printTests({'V test', V, p});
[m, low, high] = meanDirectionInterval(y);
fprintf('Mean direction %.0f degrees, 90%% confidence interval %.0f to %.0f\n', [m low high]/rad);

d = oneGroup(y);
opts.startMu = circMean(y);
fit = fitUnwrapModel(headingModel(d, 'none'), opts, 'expected direction');
post = headingEstimates(fit, d);
printEstimates({'Mean direction relative to the goal (degrees)', wrapPi(post.mu - goal), 'rotation'
    'Probability of a heading within 45 degrees of the goal', ...
    sectorProbability(post.mu - goal, post.kappa, 45*rad), 'number'});
results{2} = {y, struct('mu', post.mu, 'kappa', post.kappa, 'truth', 35*rad, 'expected', goal), ...
    'A goal at 0°'};

%% 3 and 4 Do two groups differ in direction, or in concentration?
% 3: mean directions 180 and 220 degrees, both with concentration 2.5
% 4: both with mean direction 90 degrees, concentrations 0.8 and 4
% The same model answers both questions. You do not have to choose first.
titles = {'Do two groups differ in direction?', 'Do two groups differ in concentration?'};
examples = {'two_directions', 'two_concentrations'};
truth = {[180 220]*rad, [90 90]*rad};
for i = 1:2
    fprintf('\n=== %d %s\n', i + 2, titles{i});
    y = headings(examples{i});
    treated = column('group', examples{i});
    a = y(treated == 0); b = y(treated == 1);
    [F, pF] = watsonWilliamsTest(a, b);
    [H, pH] = wallraffTest(a, b);
    [U2, pU] = watsonU2Test(a, b);
    printTests({'Watson-Williams test (direction)', F, pF
        'Wallraff test (concentration)', H, pH
        'Watson''s U2 test (any difference)', U2, pU});

    d = oneGroup(y);
    d.treated = treated; d.conditionNames = {'control', 'treated'};
    opts.startMu = [circMean(a); 0];
    fit = fitUnwrapModel(headingModel(d, 'both'), opts, examples{i});
    post = headingEstimates(fit, d);
    results{2 + i} = {{a, b}, struct('mu', post.mu, 'kappa', post.kappa, 'truth', truth{i}), ...
        {'Control', 'Treated'}};
end

%% 5 Does a treatment cause each individual to rotate?
% 25 individuals before and after a treatment. Each has its own direction, and
% the treatment causes them to rotate by 45 degrees (concentration: 3). The
% question is about the rotation of each individual.
fprintf('\n=== 5 Does a treatment cause each individual to rotate?\n');
y = headings('before_after');
treated = column('group', 'before_after');
individual = column('individual', 'before_after');
before = y(treated == 0); after = y(treated == 1);
assert(isequal(individual(treated == 0), individual(treated == 1)), 'the pairs do not match');
rotations = wrapPi(after - before);
[F, pF] = watsonWilliamsTest(before, after);
[T, pT] = hotellingTest(exp(1i*after) - exp(1i*before));
[z, pz] = rayleighTest(rotations);
printTests({'Watson-Williams test, ignoring the pairs', F, pF
    'Hotelling test of the paired difference vectors', T, pT
    'Rayleigh test of the rotations', z, pz});
[m, low, high] = meanDirectionInterval(rotations);
fprintf('Mean rotation %.0f degrees, 90%% confidence interval %.0f to %.0f\n', [m low high]/rad);

d = oneGroup(rotations);
opts.startMu = circMean(rotations);
fit = fitUnwrapModel(headingModel(d, 'none'), opts, 'rotations');
post = headingEstimates(fit, d);
results{5} = {rotations, struct('mu', post.mu, 'kappa', post.kappa, 'truth', 45*rad), 'Rotations'};

%% 6 Do individuals agree on a direction?
% 12 individuals with 10 headings each. The mean directions of the individuals
% vary around -60 degrees (between-individual concentration 3), and the headings
% of each individual around its own (within-individual concentration about 4).
fprintf('\n=== 6 Do individuals agree on a direction?\n');
y = headings('repeated_headings');
individual = column('individual', 'repeated_headings');
vectors = accumarray(individual, exp(1i*y), [], @mean);
[z, pz] = rayleighTest(y);
[zm, pm] = rayleighTest(angle(vectors));
[T, pT] = hotellingTest(vectors);
printTests({'Rayleigh test of all 120 headings (not valid)', z, pz
    'Rayleigh test of the 12 mean directions', zm, pm
    'Hotelling test of the 12 mean vectors', T, pT});

% Priors as before. The between-individual concentration is LogNormal(log(10), 1)
% and the SD of the concentration half Student-t(3, 0, 0.5).
model = makeIndividualModel(y, individual, 'beta0Prior', [2 0 1e-16], 'kappaPrior', [3 3], ...
    'kappaMuPrior', [3 log(10) 1], 'sdScale', 0.5);
opts.startMu = circMean(vectors);
fit = fitUnwrapModel(model, opts, 'repeated headings');
d = oneGroup(y); d.individual = individual;
post = headingEstimates(fit, d);
results{6} = {angle(vectors), struct('mu', post.mu, 'kappa', post.kappaMu, 'truth', -60*rad), ...
    'Mean directions of individuals'};

%% 7 Does the heading change with a continuous variable?
% 40 headings. The mean direction is 100 degrees at x = 0 and increases by 60
% degrees per unit of x. Concentration 3
fprintf('\n=== 7 Does the heading change with a continuous variable?\n');
y = headings('continuous_predictor');
x = column('x', 'continuous_predictor');
[rho, p] = circularLinearCorrelation(y, x);
printTests({'Circular-linear correlation', rho, p});

model = makeModel(y, ...
    'Xmu', [ones(numel(y), 1), x], 'muNames', {'b_Intercept', 'b_x'}, ...
    'muPrior', [2 0 1e-16; 1 0 pi/2], ... % uniform on the circle; Normal(0, pi/2)
    'Xk', ones(numel(y), 1), 'kNames', {'b_kappa_Intercept'}, 'kPrior', [3 3]);
opts.startMu = [circMean(y); 0]; % a slope can have local modes, so start at 0
fit = fitUnwrapModel(model, opts, 'continuous predictor');
b0 = getDraw(fit, 'b_Intercept'); b1 = getDraw(fit, 'b_x');
printEstimates({'Mean direction at x = 0 (degrees)', b0, 'direction'
    'Change of direction per unit of x (degrees)', b1, 'rotation'
    'Concentration', softplus(getDraw(fit, 'b_kappa_Intercept')), 'number'});
results{7} = {[x, y], struct('b0', b0, 'b1', b1, 'truth', [100 60]*rad), 'Continuous predictor'};

%% 8 Does the heading follow another direction?
% 40 individuals follow a cue, each in a different direction, with an offset of
% 30 degrees and concentration 3. The model describes the headings relative to
% the cue.
fprintf('\n=== 8 Does the heading follow another direction?\n');
y = headings('second_direction');
cue = column('x', 'second_direction');
[z, pz] = rayleighTest(y);
[rho, p] = circularCircularCorrelation(y, cue);
printTests({'Rayleigh test of the headings', z, pz
    'Circular-circular correlation', rho, p});

relative = wrapPi(y - cue);
d = oneGroup(relative);
opts.startMu = circMean(relative);
fit = fitUnwrapModel(headingModel(d, 'none'), opts, 'relative to the cue');
post = headingEstimates(fit, d);
results{8} = {relative, struct('mu', post.mu, 'kappa', post.kappa, 'truth', 30*rad, 'expected', 0), ...
    'Relative to the cue'};

%% 9 Is there more than one direction?
% 80 headings, 55% around 40 degrees and the others around -140 degrees, both with
% concentration 6. The model is a mixture of two von Mises distributions, which
% mixtureLogPosterior.m writes out with its priors.
fprintf('\n=== 9 Is there more than one direction?\n');
y = headings('opposite_directions');
[z, pz] = rayleighTest(y);
[z2, p2] = rayleighTest(2*y);
[U, pU] = raoSpacingTest(y);
printTests({'Rayleigh test', z, pz
    'Rayleigh test of the doubled angles', z2, p2
    'Rao''s spacing test', U, pU});

fprintf('\nFitting a mixture of two directions (5 parameters)\n');
axisDirection = circMean(2*y)/2; % start at the two ends of the axis
start = repmat([axisDirection; axisDirection + pi; 3; 3; 0], 1, opts.numChains);
sampler = opts; sampler.isDirection = [true; true; false; false; false];
[chains, stats] = sampleNUTS(@(theta) mixtureLogPosterior(theta, y), start, sampler);
% The two components can swap without changing the likelihood, so sort them:
% component 1 is the first one clockwise from -90 degrees
from = @(angles) mod(angles + pi/2, 2*pi);
sorted = chains;
swap = from(chains(:, 2, :)) < from(chains(:, 1, :));
sorted(:, [1 3], :) = ~swap.*chains(:, [1 3], :) + swap.*chains(:, [2 4], :);
sorted(:, [2 4], :) = ~swap.*chains(:, [2 4], :) + swap.*chains(:, [1 3], :);
sorted(:, 5, :) = (1 - 2*swap).*chains(:, 5, :);
checkConvergence(sorted, stats, sampler.isDirection);

theta = reshape(permute(sorted, [1 3 2]), [], 5);
mu = theta(:, 1:2); kappa = softplus(theta(:, 3:4)); w = logistic(theta(:, 5));
printEstimates({'Mean direction of component 1 (degrees)', mu(:, 1), 'direction'
    'Mean direction of component 2 (degrees)', mu(:, 2), 'direction'
    'Angle between them (degrees)', mu(:, 1) - mu(:, 2), 'direction'
    'Concentration of component 1', kappa(:, 1), 'number'
    'Concentration of component 2', kappa(:, 2), 'number'
    'Mixture weight of component 1', w, 'number'});
results{9} = {y, struct('mu', mu, 'kappa', kappa, 'weight', [w, 1 - w], ...
    'truth', [40 -140]*rad), 'Two directions'};

% Do two directions describe the headings better than uniform headings? A model
% with one direction is no alternative: the two directions cancel out, so its
% concentration is close to 0 and its mean direction could be anything.
[two.elpd_i, two.k] = psisLoo(mixtureLogLik(theta, y));
two.elpd = sum(two.elpd_i); two.se = sqrt(numel(y)*var(two.elpd_i));
none.elpd_i = repmat(-log(2*pi), numel(y), 1); none.elpd = sum(none.elpd_i); none.se = 0;
looCompare({'two directions', 'uniform'}, {two, none});

%% Figure
fig = plotClassicalTests(results);
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'classical_tests');
end
