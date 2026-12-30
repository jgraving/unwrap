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
% Directions are unwrapped first: chains at theta and theta + 2*pi agree.
rhat = zeros(ix.total, 1);
ess = zeros(ix.total, 1);
isDirection = false(ix.total, 1);
isDirection([ix.mOn; ix.mOff; ix.b]) = true;
for p = 1:ix.total
    x = reshape(draws(:, p, :), [], numChains);
    if isDirection(p)
        x = reshape(unwrapCircular(x(:)), [], numChains);
    end
    rhat(p) = rhatClassic(x);
    ess(p) = estimateESS(reshape(x, [], 1, numChains));
end
fprintf('\nDivergences: %d, largest R-hat: %.3f, smallest ESS: %.0f\n', ...
    sum(stats.divergent(:)), max(rhat), min(ess));
if sum(stats.divergent(:)) > 0 || max(rhat) > 1.01 || min(ess) < 400
    warning('The chains have not converged. Do not interpret the estimates.');
end

%% Results at the population level
theta = reshape(permute(draws, [1 3 2]), [], ix.total);
post.mOn = unwrapCircular(theta(:, ix.mOn));                      % population direction, light on
post.kappaMu = exp(theta(:, ix.logKappaMu));                      % between individuals, light on
post.kappaOff = softplus(theta(:, ix.a0));                        % within a typical individual
post.kappaOn = softplus(theta(:, ix.a0) + theta(:, ix.a1));
post.mOff = theta(:, ix.mOff);                                    % each beetle, light off
post.mOnIndividual = theta(:, ix.mOn) + theta(:, ix.b);           % each beetle, light on

rows = {'Mean direction of the population, light on (degrees)', post.mOn*180/pi
        'Between-individual concentration, light on', post.kappaMu
        'Within-individual concentration, light off', post.kappaOff
        'Within-individual concentration, light on', post.kappaOn
        'Change of the within-individual concentration', post.kappaOn - post.kappaOff};
fprintf('\n%-54s %8s   %s\n', 'Parameter', 'Mean', '90% HDI');
for i = 1:size(rows, 1)
    x = rows{i, 2};
    [low, high] = shortestInterval(x, 0.90);
    if i == 1 % compass directions, 0 to 360 degrees
        turn = 360*floor(mean(x)/360);
        x = x - turn; low = low - turn; high = high - turn;
    end
    fprintf('%-54s %8.1f   %.1f to %.1f\n', rows{i, 1}, mean(x), low, high);
end

%% Figure
fig = plotBeetles(d, post);
if saveFigures
    figDir = fullfile(scriptDir, 'figures_circular');
    if ~exist(figDir, 'dir'); mkdir(figDir); end
    print(fig, fullfile(figDir, 'beetle_light_pollution.png'), '-dpng', '-r300');
    print(fig, fullfile(figDir, 'beetle_light_pollution.pdf'), '-dpdf');
end
