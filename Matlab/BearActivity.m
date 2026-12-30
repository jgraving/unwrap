%% BearActivity.m
% At what time of day are black bears active, and does it differ between
% spring and autumn? A Rayleigh test of the detection times (circ_rtest in
% CircStat) looks for a single peak, so it cannot describe a day with two. It
% also ignores how long each camera recorded, and that the detections of one
% site are not independent. This model has a 24-hour and a 12-hour cycle, the
% hours of recording, and an effect of each site.
%
% The data are camera-trap records from 100 sites (Iannarilli et al. 2025). See
% https://circularstats.org/unwrap/notebooks/bear_activity/
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer). The data are downloaded on the first run.
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs
%  saveFigures = true;   write bear_activity.png and .pdf to
%                        Matlab/figures_circular

if ~exist('quickTest', 'var'); quickTest = false; end
if ~exist('saveFigures', 'var'); saveFigures = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data
d = bearData(fullfile(scriptDir, 'circular_datasets', 'black_bears.csv'));
fprintf('%d hours with a bear in %d hours of recording at %d sites\n', ...
    sum(d.success), sum(d.trials), d.J);
X = dailyCycles(d.hour, d.spring);
xMean = mean(X, 1);
Xc = X - xMean;

%% Fit the model
% The model and its priors are written out in bearLogPosterior.m.
% With 1,000 warm-up steps and 1,000 draws per chain, the intercept just missed
% the limit (R-hat 1.0109, bulk ESS 621, no divergences), so the chains are longer.
opts = struct('numWarmup', 2000, 'numSamples', 2000, 'targetAccept', 0.8);
numChains = 4;
if quickTest
    opts.numWarmup = 100; opts.numSamples = 100; numChains = 2;
end
rng(42);
numPar = 1 + size(X, 2) + 1 + d.J;
start = -1 + 2*rand(numPar, numChains);
start(1, :) = -6 + start(1, :);
[draws, stats] = sampleNUTS(@(theta) bearLogPosterior(theta, d, Xc), start, opts);
check = checkConvergence(draws, stats, false(numPar, 1));

%% Time of the peaks
% The highest activity in the morning (3:00 to 13:00) and in the evening (13:00
% to 3:00) in every draw. These are times on a clock, so their mean and
% interval are calculated on the circle.
theta = reshape(permute(draws, [1 3 2]), [], numPar);
b = theta(:, 2:10);
sd = exp(theta(:, 11));
hours = (0:0.1:23.9)';
morning = hours >= 3 & hours < 13;
logOdds = cell(1, 2); % of a typical site, draws x hours: spring, autumn
peaks = cell(2, 2);   % season x (morning, evening)
for s = 1:2
    logOdds{s} = theta(:, 1) + b*(dailyCycles(hours, s == 1) - xMean)';
    windows = {morning, ~morning};
    for w = 1:2
        inWindow = hours(windows{w});
        [~, i] = max(logOdds{s}(:, windows{w}), [], 2);
        peaks{s, w} = inWindow(i);
    end
end
amplitude = @(c, s) hypot(c(:, 1) + s*c(:, 3), c(:, 2) + s*c(:, 4));
printEstimates({
    'Spring: time of the morning peak', peaks{1, 1}, 'clock'
    'Spring: time of the evening peak', peaks{1, 2}, 'clock'
    'Autumn: time of the evening peak', peaks{2, 2}, 'clock'
    'Spring: amplitude of the 24-hour cycle (log-odds)', amplitude(b(:, [1 2 6 7]), 1), 'number'
    'Spring: amplitude of the 12-hour cycle (log-odds)', amplitude(b(:, [3 4 8 9]), 1), 'number'
    'Autumn: amplitude of the 24-hour cycle (log-odds)', amplitude(b(:, [1 2 6 7]), 0), 'number'
    'Autumn: amplitude of the 12-hour cycle (log-odds)', amplitude(b(:, [3 4 8 9]), 0), 'number'
    'Differences between sites (SD, log-odds)', sd, 'number'});

%% Figure
% Rate over the sites of the study, weighted by their hours of recording, so
% that it can be compared with the observed rate. 500 draws are enough here.
use = round(linspace(1, size(theta, 1), min(500, size(theta, 1))));
siteEffects = sd(use).*theta(use, 12:end);
rates = cell(1, 2);
for s = 1:2
    weight = accumarray(d.site, d.trials.*(d.spring == (s == 1)), [d.J 1]);
    rates{s} = zeros(numel(use), numel(hours));
    for j = 1:d.J
        rates{s} = rates{s} + 1000*weight(j)/sum(weight)*logistic(logOdds{s}(use, :) + siteEffects(:, j));
    end
end
fig = plotBears(d, hours, rates);
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'bear_activity');
end
