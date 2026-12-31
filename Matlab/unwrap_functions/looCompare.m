function comparison = looCompare(names, los)
    % Table of models, best first, with the difference in ELPD from the best
    % model and its standard error, as loo_compare in R. names and los are cell
    % arrays with the name and the looUnwrap result of each model. Returns the
    % columns as fields of a struct.
    elpd = cellfun(@(l) l.elpd, los(:));
    se = cellfun(@(l) l.se, los(:));
    [~, order] = sort(elpd, 'descend');
    best = los{order(1)};
    seOfDiff = cellfun(@(l) seDiff(l, best), los(:));
    names = names(:);
    comparison = struct('names', {names(order)}, 'elpdDiff', elpd(order) - best.elpd, ...
        'seDiff', seOfDiff(order), 'elpd', elpd(order), 'se', se(order));
    fprintf('\nLeave-one-out comparison (ELPD, higher is better)\n');
    fprintf('%-34s %10s %8s %10s %8s\n', 'Model', 'Difference', 'SE', 'ELPD', 'SE');
    for i = 1:numel(order)
        fprintf('%-34s %10.1f %8.1f %10.1f %8.1f\n', comparison.names{i}, ...
            comparison.elpdDiff(i), comparison.seDiff(i), comparison.elpd(i), comparison.se(i));
    end
end
