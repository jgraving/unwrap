function check = predictiveCheck(y, yRep, cellNames, cellOf, varargin)
    % Compare one summary of the observed headings with the same summary of headings
    % that the model simulates, in every cell of the data, such as a treatment.
    % An observed value outside the interval shows something in the data that the
    % model does not reproduce.
    %
    %  y          observed headings, radians
    %  yRep       simulated headings, draws x headings (see simulateHeadings)
    %  cellNames  names of the cells
    %  cellOf     number of the cell of each heading
    %
    % Options, as name and value:
    %  'statistic'  'resultantLength' (default): how closely the headings agree;
    %               'meanDirection'; or a function of a matrix of headings that
    %               returns one number per row
    %  'group'      number of the individual of each heading. The summary is then
    %               computed from the mean direction of each individual. Simulate yRep
    %               for new individuals.
    %  'label'      name of the summary for the printed table
    %
    % check has one row per cell in observed, mean, low, high (90% interval) and
    % inside. Directions are in radians.
    options = struct('statistic', 'resultantLength', 'group', [], 'label', '');
    for i = 1:2:numel(varargin); options.(varargin{i}) = varargin{i + 1}; end
    y = y(:)';
    if size(yRep, 2) ~= numel(y); error('yRep needs one column per heading.'); end
    circular = false;
    statistic = options.statistic;
    if ischar(statistic)
        switch statistic
            case 'resultantLength'
                statistic = @(a) abs(mean(exp(1i*a), 2)); name = 'Mean resultant length';
            case 'meanDirection'
                statistic = @directionOfRows; name = 'Mean direction (degrees)';
                circular = true;
            otherwise
                error('Unknown statistic %s.', statistic);
        end
    else
        name = func2str(statistic);
    end
    if ~isempty(options.group); name = [name ' of the individual directions']; end
    if ~isempty(options.label); name = options.label; end
    n = numel(cellNames);
    check = struct('observed', zeros(n, 1), 'mean', zeros(n, 1), 'low', zeros(n, 1), ...
        'high', zeros(n, 1), 'inside', false(n, 1));
    scale = 1; if circular; scale = 180/pi; end
    fprintf('\n%s\n%-30s %9s %10s   %-18s %s\n', name, '', 'Observed', 'Simulated', ...
        '90% interval', 'Inside');
    for c = 1:n
        here = cellOf(:)' == c;
        observed = y(here); simulated = yRep(:, here);
        if ~isempty(options.group)
            group = options.group(here);
            observed = directionsOfGroups(observed, group);
            simulated = directionsOfGroups(simulated, group);
        end
        value = statistic(observed);
        draws = statistic(simulated);
        if circular
            draws = unwrapCircular(draws);
            value = mean(draws) + wrapPi(value - mean(draws));
        end
        [low, high] = shortestInterval(draws, 0.90);
        check.observed(c) = value; check.mean(c) = mean(draws);
        check.low(c) = low; check.high(c) = high;
        check.inside(c) = value >= low && value <= high;
        answer = {'no', 'yes'};
        fprintf('%-30s %9.2f %10.2f   %-18s %s\n', cellNames{c}, value*scale, mean(draws)*scale, ...
            sprintf('%.2f to %.2f', low*scale, high*scale), answer{1 + check.inside(c)});
    end
end

function directions = directionOfRows(angles)
    directions = angle(mean(exp(1i*angles), 2));
end

function directions = directionsOfGroups(angles, group)
    groups = unique(group(:))';
    directions = zeros(size(angles, 1), numel(groups));
    for i = 1:numel(groups)
        directions(:, i) = directionOfRows(angles(:, group == groups(i)));
    end
end
