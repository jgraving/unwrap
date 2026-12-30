%% BeetleLightPollution.m
% Does a floodlight attract dung beetles, and do different beetles then move
% in more similar directions? This script fits the main model of the beetle
% example (https://circularstats.org/unwrap/notebooks/beetle_light_pollution/)
% to the data of Foster et al. (2021): ten beetles, about ten exits each with
% the light off and on.
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer). The data are downloaded on the first run.
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs
%  saveFigures = true;   write beetle_light_pollution.png and .pdf to
%                        Matlab/figures_circular

if ~exist('quickTest', 'var'); quickTest = false; end
if ~exist('saveFigures', 'var'); saveFigures = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data
d = beetleData(fullfile(scriptDir, 'circular_datasets', 'SecurityLightBergsig.txt'));
fprintf('%d directions of %d beetles, %d with the light on\n', ...
    numel(d.y), d.J, sum(d.light));

%% Fit the model
% The model and its priors are written out in beetleLogPosterior.m.
opts = struct('numWarmup', 2000, 'numSamples', 2000, 'targetAccept', 0.9);
numChains = 4;
if quickTest
    opts.numWarmup = 200; opts.numSamples = 200; numChains = 2;
end
rng(42);
ix = beetleParameters(d.J);
start = -1 + 2*rand(ix.total, numChains);
start(ix.mOff, :) = -pi + 2*pi*rand(d.J, numChains); % any direction
start(ix.mOn, :) = -pi + 2*pi*rand(1, numChains);
start(ix.logKappaMu, :) = log(30) + start(ix.logKappaMu, :);
[draws, stats] = sampleNUTS(@(theta) beetleLogPosterior(theta, d), start, opts);

%% Check convergence
isDirection = false(ix.total, 1);
isDirection([ix.mOn; ix.mOff; ix.b]) = true;
[rhat, ess] = checkConvergence(draws, stats, isDirection);

%% Results at the population level
theta = reshape(permute(draws, [1 3 2]), [], ix.total);
post.mOn = unwrapCircular(theta(:, ix.mOn));                      % population direction, light on
post.kappaMu = exp(theta(:, ix.logKappaMu));                      % between individuals, light on
post.kappaOff = softplus(theta(:, ix.a0));                        % within a typical individual
post.kappaOn = softplus(theta(:, ix.a0) + theta(:, ix.a1));
post.mOff = theta(:, ix.mOff);                                    % each beetle, light off
post.mOnIndividual = theta(:, ix.mOn) + theta(:, ix.b);           % each beetle, light on

printEstimates({
    'Mean direction of the population, light on (degrees)', post.mOn, 'direction'
    'Between-individual concentration, light on', post.kappaMu, 'number'
    'Within-individual concentration, light off', post.kappaOff, 'number'
    'Within-individual concentration, light on', post.kappaOn, 'number'
    'Change of the within-individual concentration', post.kappaOn - post.kappaOff, 'number'});

%% Figure
fig = plotBeetles(d, post);
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'beetle_light_pollution');
end
