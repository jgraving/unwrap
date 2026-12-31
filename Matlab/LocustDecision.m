%% LocustDecision.m
% Does each animal keep to one direction, or switch between two? This script fits
% the two models of the locust decision example
% (https://circularstats.org/unwrap/notebooks/locust_decision/) to 2,383 steps of
% 51 locusts that walked between two virtual groups, one on each side, both
% marching forward (Sayin et al. 2025).
%
% In the first model, each locust has one mean direction. In the second, each of its
% steps goes in one of two directions, a mixture of two von Mises distributions. The
% mixture weight is the share of steps in the first direction. Directions,
% concentrations and weights differ between locusts.
%
% The first run downloads the table of steps, which was made by the Python example.
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer).
%
% To use your own data, replace d by a struct with the fields y (headings in
% radians), individual (numbers from 1 to J) and J, and check that the priors in
% directionsLogPosterior.m suit your animals.
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs
%  saveFigures = true;   write locust_decision.png and .pdf to Matlab/figures_circular

if ~exist('quickTest', 'var'); quickTest = false; end
if ~exist('saveFigures', 'var'); saveFigures = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data
d = locustData(fullfile(scriptDir, 'circular_datasets', 'locust_decision_steps.csv'));
fprintf('%d steps of %d locusts\n', numel(d.y), d.J);

%% Fit both models
% The models and their priors are written out in directionsLogPosterior.m. The two
% directions of the second model have no order, so sortDirections puts them in the
% same order in every draw before the chains are checked.
opts = struct('numWarmup', 2000, 'numSamples', 2000, 'targetAccept', 0.9);
numChains = 4;
if quickTest
    opts.numWarmup = 100; opts.numSamples = 50; opts.maxDepth = 6; numChains = 2;
end
rng(42);
modelNames = {'one direction', 'two directions'};
[draws, names, los, checks] = deal(cell(1, 2));
for K = 1:2
    fprintf('\nFitting the model with %s\n', modelNames{K});
    ix = directionsParameters(d.J, K);
    start = -1 + 2*rand(ix.total, numChains);
    start(ix.logKappaMu, :) = log(30) + 0.3*start(ix.logKappaMu, :);
    opts.isDirection = false(ix.total, 1);
    opts.isDirection([ix.mu0(:); ix.direction(:)]) = true;
    [chains, stats] = sampleNUTS(@(theta) directionsLogPosterior(theta, d, K), start, opts);
    [sorted, names{K}, isDirection] = sortDirections(chains, d.J, K);
    checks{K} = checkConvergence(sorted, stats, isDirection);
    draws{K} = reshape(permute(sorted, [1 3 2]), [], numel(names{K}));

    theta = reshape(permute(chains, [1 3 2]), [], ix.total);
    logLik = zeros(size(theta, 1), numel(d.y));
    for s = 1:size(theta, 1)
        [~, ~, ll] = directionsLogPosterior(theta(s, :), d, K);
        logLik(s, :) = ll';
    end
    [los{K}.elpd_i, los{K}.k] = psisLoo(logLik);
    if any(los{K}.k > 0.7)
        warning('%d of %d steps with Pareto k > 0.7: their scores are unreliable.', ...
            sum(los{K}.k > 0.7), numel(d.y));
    end
    los{K}.elpd = sum(los{K}.elpd_i);
    los{K}.se = sqrt(numel(d.y)*var(los{K}.elpd_i));
end

%% Compare the models
% How well does each model predict a step from the other steps of the same locust?
comparison = looCompare(modelNames, los);
fprintf('Highest Pareto k: %.2f (one direction), %.2f (two directions)\n', ...
    max(los{1}.k), max(los{2}.k));

%% Results for the population, from the model with two directions
column = @(name) draws{2}(:, strcmp(names{2}, name));
mu0 = column('mu0'); kappa0 = column('kappa0');
kappaMu = column('kappaMu'); sdKappa = column('sdKappa');
weight0 = column('weight0');
rows = cell(0, 3);
for k = 1:2
    rows = [rows; {
        sprintf('Direction %d: mean direction (degrees)', k), mu0(:, k), 'rotation'
        sprintf('Direction %d: within-individual concentration', k), kappa0(:, k), 'number'
        sprintf('Direction %d: between-individual concentration', k), kappaMu(:, k), 'number'
        sprintf('Direction %d: SD of the concentration', k), sdKappa(:, k), 'number'}]; %#ok<AGROW>
end
% Density of the headings of a typical locust toward the groups and straight ahead
weights = [weight0, 1 - weight0];
density = @(angle) sum(weights.*exp(kappa0.*cos(angle - mu0) - log(2*pi) - logBesselI0(kappa0)), 2);
forward = density(0);
lateral = (density(-pi/2) + density(pi/2))/2;
rows = [rows; {
    'Mixture weight of direction 1', weight0, 'number'
    'SD of the mixture weight (logit)', column('sdWeight'), 'number'
    'Density straight ahead', forward, 'number'
    'Density toward the groups', lateral, 'number'
    'Density toward the groups / straight ahead', lateral./forward, 'number'}];
printEstimates(rows);

%% Check what each model reproduces
% Simulate locusts from the population of each model, with as many steps as the
% real ones, and compare the share of steps within 45 degrees of straight ahead.
simulated = cell(1, 2);
for K = 1:2
    use = round(linspace(1, size(draws{K}, 1), min(1000, size(draws{K}, 1))));
    simulated{K} = simulateDirections(draws{K}(use, :), names{K}, d, true);
    predictiveCheck(d.y, simulated{K}, modelNames(K), ones(size(d.y)), ...
        'statistic', @(y) mean(abs(wrapPi(y)) < pi/4, 2), 'label', 'Share of steps straight ahead');
end

%% Figure
fig = plotLocusts(d, simulated, column('weight'));
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'locust_decision');
end
