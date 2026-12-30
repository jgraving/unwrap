%% PeriwinkleRegression.m
% Does the heading of a snail change with the distance that it moves? A
% circular-linear correlation (circ_corrcl in CircStat) says whether the two
% are associated. This circular regression also estimates the mean direction
% at each distance, how fast it changes, and how concentrated the headings are.
%
% The data are 31 blue periwinkles that were moved down the shore (Fisher
% 1993, Appendix B.20). The model is fitted twice, to the recorded headings and
% to the same headings after adding 90 degrees. The conclusions must not
% depend on where the angles start, and with this model they do not. See
% https://circularstats.org/unwrap/notebooks/periwinkle_rotation/
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer). The data are downloaded on the first run.
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs
%  saveFigures = true;   write periwinkle_regression.png and .pdf to
%                        Matlab/figures_circular

if ~exist('quickTest', 'var'); quickTest = false; end
if ~exist('saveFigures', 'var'); saveFigures = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data
% Distance in cm, and heading in radians, clockwise from north
dataFile = fullfile(scriptDir, 'circular_datasets', 'periwinkles.csv');
fetchStudyData(dataFile, 'periwinkle_rotation/periwinkles.csv');
snails = dlmread(dataFile, ',', 1, 0);
distance = snails(:, 1);
heading = snails(:, 2);
x = log1p(distance); % the predictor
xMean = mean(x);
headings = {heading, heading + pi/2};
titles = {'Recorded headings', 'Headings rotated by 90 degrees'};

%% Fit the model to both versions of the headings
% The model and its priors are written out in periwinkleLogPosterior.m.
opts = struct('numWarmup', 1000, 'numSamples', 1000, 'targetAccept', 0.8);
numChains = 4;
if quickTest
    opts.numWarmup = 200; opts.numSamples = 200; numChains = 2;
end
rng(42);
fits = cell(1, 2);
for f = 1:2
    fprintf('\n%s\n', titles{f});
    y = wrapPi(headings{f});
    start = -1 + 2*rand(3, numChains);
    start(1, :) = pi*start(1, :); % any direction
    [draws, stats] = sampleNUTS(@(theta) periwinkleLogPosterior(theta, y, x - xMean), start, opts);
    fits{f}.draws = draws;
    [fits{f}.rhat, fits{f}.ess] = checkConvergence(draws, stats, [true false false]);

    theta = reshape(permute(draws, [1 3 2]), [], 3);
    fits{f}.b0 = theta(:, 1);
    fits{f}.b1 = theta(:, 2);
    fits{f}.kappa = exp(theta(:, 3));
    fits{f}.xMean = xMean;
    % Rotate the directions back, so that both tables should show the same
    direction = @(cm) fits{f}.b0 + fits{f}.b1*(log1p(cm) - xMean) - (f - 1)*pi/2;
    printEstimates({
        'Mean direction at 5 cm (degrees)', direction(5), 'direction'
        'Mean direction at 20 cm (degrees)', direction(20), 'direction'
        'Mean direction at 100 cm (degrees)', direction(100), 'direction'
        'Slope (radians per unit of log(1 + distance))', fits{f}.b1, 'number'
        'Concentration', fits{f}.kappa, 'number'});
end

%% Figure
fig = plotPeriwinkles(distance, headings, fits, titles);
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'periwinkle_regression');
end
