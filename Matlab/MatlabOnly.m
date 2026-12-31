%% MatlabOnly.m
% The smallest example of a model built with makeModel: a circular regression
% of 21 headings, in which a predictor x can change both the mean direction and
% the concentration. UnwrapStan.m fits the same model with Stan.
%
%  y ~ vonMises(mu, kappa)
%  mu    = b_Intercept + b_x*(x - mean(x))
%  kappa = softplus(b_kappa_Intercept + b_kappa_x*(x - mean(x)))
%
% To use your own predictors, change the columns of Xmu (mean direction) and Xk
% (concentration), with one name and one row of priors per column.
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer).
%
% Set before running, if you like:
%  quickTest = true;     short chains, only to check that the script runs

if ~exist('quickTest', 'var'); quickTest = false; end
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));

%% Data
x = (-1:0.1:1)';
y = [5.65 6.15 5.86 6.13 5.99 6.12 5.96 0.12 6.13 6.27 ...
     6.21 0.07 6.19 0.10 0.25 0.04 0.30 0.35 0.37 0.40 0.36]'; % radians
xc = x - mean(x);
X = [ones(numel(x), 1), xc];

%% Model
% A prior on a direction is a row [1 mean sd] (Normal) or [2 mean kappa] (von
% Mises), and a prior on the concentration a row [mean sd] (Normal, before the
% softplus). With a concentration of 1e-16, the prior on the direction at the
% mean of x is uniform on the circle.
m = makeModel(y, ...
    'Xmu', X, 'muNames', {'b_Intercept', 'b_x'}, 'muPrior', [2 0 1e-16; 1 0 pi/2], ...
    'Xk', X, 'kNames', {'b_kappa_Intercept', 'b_kappa_x'}, ...
    'kPrior', [log1p(exp(2)) 1; 0 0.5]);

%% Fit
opts = struct('numChains', 4, 'numWarmup', 1000, 'numSamples', 1000, 'targetAccept', 0.8);
if quickTest
    opts.numWarmup = 200; opts.numSamples = 200;
end
rng(42);
fit = fitUnwrapModel(m, opts, 'circular regression');
printSummary(fit);

%% Predictions
% Mean direction along x with its 90% interval. The directions are unwrapped
% around the prediction at the smallest x, so the line has no jumps.
grid = linspace(min(x), max(x), 100)';
b0 = getDraw(fit, 'b_Intercept'); b1 = getDraw(fit, 'b_x');
middle = zeros(100, 1); low = middle; high = middle;
for i = 1:100
    mu = unwrapCircular(b0 + b1*(grid(i) - mean(x)));
    middle(i) = mean(mu);
    [low(i), high(i)] = shortestInterval(mu, 0.90);
end
turn = unwrap(middle) - middle;
blue = [0.18 0.39 0.68];
figure('Name', 'Circular regression', 'Color', 'w');
hold on;
patch([grid; flipud(grid)], [low + turn; flipud(high + turn)]*180/pi, blue, ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');
plot(grid, (middle + turn)*180/pi, '-', 'Color', blue, 'LineWidth', 1.5);
plot(x, wrapPi(y)*180/pi, 'o', 'Color', [0.23 0.23 0.23], 'MarkerSize', 4);
set(gca, 'TickDir', 'out', 'Box', 'off', 'FontName', 'Arial');
xlabel('x'); ylabel('Heading (degrees)');
