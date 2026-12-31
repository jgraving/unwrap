%% BatHoming.m
% Do bats fly less precisely toward their goal when their senses are disturbed,
% or do they spend less of the flight directed at anything? A mixture model
% separates the two. This script fits the mixture of the bat example
% (https://circularstats.org/unwrap/notebooks/bat_homing/) to the flights of 67
% Kuhl's pipistrelles (Goldshtein et al. 2024), cut into steps of 20 m. Each
% bearing is measured from the direction to the goal, the roost or a lake.
%
% The model says that a step is either directed, with a bearing from a von
% Mises distribution, or has any bearing. The mixture weight is the share of
% directed steps. Direction, concentration and weight differ between bats and
% between treatments. Each bat had one treatment: control, covered eyes, covered
% eyes and a magnet, or both of these and a blocked sense of smell.
%
% The first run downloads the table of steps, which was made by the Python example.
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer).
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs
%  saveFigures = true;   write bat_homing.png and .pdf to Matlab/figures_circular

if ~exist('quickTest', 'var'); quickTest = false; end
if ~exist('saveFigures', 'var'); saveFigures = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data
d = batData(fullfile(scriptDir, 'circular_datasets', 'bat_homing_steps.csv'));
fprintf('%d steps of %d bats\n', numel(d.y), d.J);

%% Fit the model
% The model and its priors are written out in batLogPosterior.m.
opts = struct('numWarmup', 2000, 'numSamples', 2000, 'targetAccept', 0.9);
numChains = 4;
if quickTest
    opts.numWarmup = 150; opts.numSamples = 100; numChains = 2;
end
rng(42);
ix = batParameters(d.J);
start = -1 + 2*rand(ix.total, numChains);
start(ix.logKappaMu, :) = log(30) + start(ix.logKappaMu, :);
[draws, stats] = sampleNUTS(@(theta) batLogPosterior(theta, d), start, opts);

%% Check convergence
isDirection = false(ix.total, 1);
isDirection([ix.mu0; ix.muTreatment; ix.direction]) = true;
check = checkConvergence(draws, stats, isDirection);

%% Results for a typical bat of each treatment
theta = reshape(permute(draws, [1 3 2]), [], ix.total);
withControl = @(x) [zeros(size(x, 1), 1), x]; % the control has no effect
post.mu = theta(:, ix.mu0) + withControl(theta(:, ix.muTreatment));
post.kappa = softplus(theta(:, ix.a0) + withControl(theta(:, ix.aTreatment)));
post.weight = logistic(theta(:, ix.b0) + withControl(theta(:, ix.bTreatment)));
post.kappaMu = exp(theta(:, ix.logKappaMu));
% The same for each bat
X = double(d.treatment == 2:4)';
post.muBat = theta(:, ix.direction);
post.kappaBat = softplus(theta(:, ix.a0) + theta(:, ix.aTreatment)*X ...
    + exp(theta(:, ix.logSdA)).*theta(:, ix.zA));
post.weightBat = logistic(theta(:, ix.b0) + theta(:, ix.bTreatment)*X ...
    + exp(theta(:, ix.logSdB)).*theta(:, ix.zB));

rows = cell(0, 3);
for t = 1:4
    rows = [rows; {
        ['Direction from the goal (degrees), ' d.names{t}], post.mu(:, t), 'rotation'
        ['Within-individual concentration, ' d.names{t}], post.kappa(:, t), 'number'
        ['Mixture weight, ' d.names{t}], post.weight(:, t), 'number'}]; %#ok<AGROW>
end
rows(end + 1, :) = {'Between-individual concentration', post.kappaMu, 'number'};
printEstimates(rows);

%% Figure
fig = plotBats(d, post);
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'bat_homing');
end
