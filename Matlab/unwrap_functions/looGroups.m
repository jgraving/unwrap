function lo = looGroups(fit, opts)
    % Leave-one-individual-out: how well a model predicts all headings of an
    % individual from the other individuals. The individual's own direction and
    % concentration are integrated out (see groupLogLik). lo has the fields of
    % looUnwrap, with one value per individual in elpd_i and k, for looCompare.
    %
    % The scores are approximated from the one fit. For individuals with a Pareto k
    % above 0.7 the approximation is unreliable. With opts.reloo = true, the model is
    % fitted again without each of them, at most opts.maxRefits.
    m = fit.m;
    [lo.elpd_i, lo.k] = psisLoo(groupLogLik(fit.pooled, m));
    bad = find(lo.k > 0.7);
    if ~isempty(bad) && opts.reloo && numel(bad) <= opts.maxRefits
        fprintf('%s: %d individuals with Pareto k > 0.7, refitting without them\n', ...
            fit.name, numel(bad));
        for j = bad(:)'
            % The individual stays in the model, without headings
            without = subsetModel(m, m.g ~= j);
            fitJ = fitUnwrapModel(without, opts, sprintf('%s without individual %d', fit.name, j));
            LL = groupLogLik(fitJ.pooled, m);
            lo.elpd_i(j) = logSumExp(LL(:, j)) - log(size(LL, 1));
        end
    elseif ~isempty(bad)
        warning('%s: %d of %d individuals with Pareto k > 0.7', fit.name, numel(bad), m.J);
    end
    lo.elpd = sum(lo.elpd_i);
    lo.se = sqrt(m.J*var(lo.elpd_i));
end
