function cells = headingCells(m)
    % Headings of a model of makeModel that share an individual and all predictors,
    % and so a mean direction and a concentration. cells has one row per cell in
    %  first         a heading of the cell, for its predictors
    %  individual    number of the individual
    %  n, C, S       number of headings, and sums of their cosines and sines
    %  offsetGroup,  the individual direction that the cell uses: row offsetRow of
    %   offsetRow    m.groups(offsetGroup).A (0 if it has none)
    % and in ofHeading the cell of each heading.
    [~, first, ofHeading] = unique([m.g, m.Xmu, m.Xk, m.Zr, m.Zb], 'rows');
    cells.first = first(:);
    cells.ofHeading = ofHeading(:);
    cells.individual = m.g(cells.first);
    cells.n = accumarray(cells.ofHeading, 1);
    cells.C = accumarray(cells.ofHeading, cos(m.Y));
    cells.S = accumarray(cells.ofHeading, sin(m.Y));
    cells.offsetGroup = zeros(size(cells.first));
    cells.offsetRow = zeros(size(cells.first));
    for c = 1:numel(cells.first)
        coefficients = m.Zb(cells.first(c), :);
        if ~any(coefficients); continue; end
        for gI = 1:numel(m.groups)
            row = find(all(m.groups(gI).A == coefficients, 2), 1);
            if ~isempty(row)
                cells.offsetGroup(c) = gI; cells.offsetRow(c) = row;
                break
            end
        end
        if cells.offsetRow(c) == 0
            error('The model has no von Mises distribution for the direction of an individual at some values of the predictors.');
        end
    end
end
