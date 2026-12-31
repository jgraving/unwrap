%% AnalyzeYourData.m
% Start here with your own headings. This script answers, with one model:
%
%  * What is the mean direction, and how concentrated are the headings?
%  * Does a treatment change the direction, the concentration, or both?
%  * How much do the individuals differ, if each was measured several times?
%
% Put your headings in a CSV file with one row per heading and the column names
% in the first line, for example
%
%   heading,individual,treatment
%   12.5,beetle1,control
%   48.0,beetle1,dark
%
% and change the settings below. As it is, the script runs on simulated data
% (circular_datasets/example_headings.csv), in which the treatment causes the animals to rotate by 30
% degrees clockwise and does not change the concentration.
%
% It needs no toolbox and no Stan, and runs in MATLAB (R2016b or newer) and in
% GNU Octave (7 or newer).

%% Settings
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'unwrap_functions'));
if ~exist('settings', 'var') % you can also set them before you run the script
    settings.dataFile = fullfile(scriptDir, 'circular_datasets', 'example_headings.csv');
    settings.units = 'radians';           % or 'degrees'
    settings.columns.heading = 'heading';
    settings.columns.individual = 'individual';   % '' if every animal has one heading
    settings.columns.treatment = 'treatment';     % '' if there is no treatment
    settings.columns.control = 'control';       % value of that column for the control
end
if ~exist('quickTest', 'var'); quickTest = false; end       % true: short chains
if ~exist('saveFigures', 'var'); saveFigures = false; end   % true: write the figure to figures_circular

%% Data
d = headingData(settings.dataFile, settings.columns, settings.units);

%% Fit the models
% headingModel.m gives the model and its priors. The first model is the one to
% report: it estimates every effect. The others leave effects out, and are
% there for the comparison. They are not needed without a treatment.
opts = struct('numChains', 4, 'numWarmup', 2000, 'numSamples', 2000, ...
    'targetAccept', 0.95, 'reloo', false, 'maxRefits', 10);
if quickTest
    opts.numChains = 2; opts.numWarmup = 150; opts.numSamples = 150;
end
rng(42);
effects = {'both', 'direction', 'concentration', 'none'};
if isempty(d.treated); effects = {'none'}; end
fits = cell(size(effects));
for i = 1:numel(effects)
    fits{i} = fitUnwrapModel(headingModel(d, effects{i}), opts, ['effect on: ' effects{i}]);
end

%% Estimates
% Check first that the chains of this model converged (no warning above). If
% not, increase numWarmup and numSamples.
post = headingEstimates(fits{1}, d);

%% Check the model
% Simulate headings from the model and compare them with yours. The first check is
% for the same individuals: do the headings agree as closely as the model says? The
% second is for new individuals, and compares the mean directions of individuals:
% do the individuals agree as closely as the model says?
condition = ones(size(d.y));
if ~isempty(d.treated); condition = d.treated + 1; end
predictiveCheck(d.y, simulateHeadings(fits{1}), d.conditionNames, condition);
if ~isempty(d.individual)
    predictiveCheck(d.y, simulateHeadings(fits{1}, true), d.conditionNames, condition, ...
        'group', d.individual);
end

%% Compare the models
% How well does each model predict headings that it was not fitted to? A
% difference within about two standard errors does not favour either model. Report
% the estimates in any case: they say how large an effect is, and how certain.
%
% There are two comparisons. The first leaves out single headings, and so predicts
% other headings of the same individuals. The second leaves out all headings of an
% individual, and so predicts new individuals. Use the second if your question is
% about the population. It needs more than a few individuals.
%
% A warning about Pareto k means that the score is a poor approximation for those
% headings or individuals. If the comparison is close, set opts.reloo = true above,
% which fits the model again without each of them. That can take hours.
if numel(fits) > 1
    los = cellfun(@(fit) looUnwrap(fit, opts), fits, 'UniformOutput', false);
    fprintf('\nLeaving out single headings');
    comparison = looCompare(strcat({'effect on: '}, effects), los);
    if ~isempty(d.individual)
        groupLos = cellfun(@(fit) looGroups(fit, opts), fits, 'UniformOutput', false);
        fprintf('\nLeaving out whole individuals');
        groupComparison = looCompare(strcat({'effect on: '}, effects), groupLos);
    end
end

%% Figure
fig = plotHeadings(d, post);
if saveFigures
    saveExampleFigure(fig, fullfile(scriptDir, 'figures_circular'), 'analyze_your_data');
end
