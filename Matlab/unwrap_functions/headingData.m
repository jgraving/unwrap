function d = headingData(dataFile, columns, units)
    % Read a table of headings for AnalyzeYourData.m and check it.
    %
    %  dataFile  CSV file with one row per heading
    %  columns   struct with the column names: heading, individual ('' if every
    %            animal has one heading), treatment ('' if there is none) and
    %            control (the value of the treatment column for the control)
    %  units     'degrees' or 'radians'
    %
    % d has the fields y (radians), individual (numbers from 1, or empty),
    % individualNames, treated (0 for the control and 1 for the treatment, or
    % empty) and conditionNames. Rows with a missing value are left out.
    raw = readData(dataFile);
    y = column(raw, columns.heading);
    if ~isnumeric(y); error('The column %s holds text.', columns.heading); end
    keep = ~isnan(y);
    individual = {}; condition = {};
    if ~isempty(columns.individual)
        individual = asText(column(raw, columns.individual));
        keep = keep & ~isMissing(individual);
    end
    if ~isempty(columns.treatment)
        condition = asText(column(raw, columns.treatment));
        keep = keep & ~isMissing(condition);
    end
    if any(~keep)
        fprintf('Left out %d rows with a missing value\n', sum(~keep));
    end
    y = y(keep);
    switch units
        case 'degrees'
            if max(abs(y)) <= 2*pi
                warning('All headings are between -6.3 and 6.3. Are they in radians?');
            end
            y = y*pi/180;
        case 'radians'
            if max(abs(y)) > 4*pi
                error('Some headings are larger than two turns in radians. Are they in degrees?');
            end
        otherwise
            error('units must be ''degrees'' or ''radians''.');
    end
    d = struct('y', wrapPi(y), 'individual', [], 'individualNames', {{}}, ...
        'treated', [], 'conditionNames', {{''}});
    if ~isempty(individual)
        [d.individualNames, ~, d.individual] = unique(individual(keep));
        d.individual = d.individual(:);
        if max(accumarray(d.individual, 1)) == 1
            error(['Every individual has one heading, so its own direction cannot be ' ...
                'estimated. Set the name of the individual column to ''''.']);
        end
    end
    if ~isempty(condition)
        condition = condition(keep);
        control = asText(columns.control);
        levels = unique(condition);
        isControl = strcmp(levels, control);
        if numel(levels) ~= 2 || ~any(isControl)
            error('The treatment column must hold two values, one of them %s. It holds: %s.', ...
                control{1}, strjoin(levels(:)', ', '));
        end
        d.treated = double(~strcmp(condition, control));
        d.conditionNames = [levels(isControl), levels(~isControl)];
    end
    fprintf('%d headings', numel(d.y));
    if ~isempty(d.individual); fprintf(' of %d individuals', numel(d.individualNames)); end
    if ~isempty(d.treated)
        fprintf(', %d in %s and %d in %s', sum(~d.treated), d.conditionNames{1}, ...
            sum(d.treated), d.conditionNames{2});
    end
    fprintf('\n');
end

function values = column(raw, name)
    if ~isfield(raw, name)
        error('There is no column %s. The columns are: %s.', name, ...
            strjoin(fieldnames(raw)', ', '));
    end
    values = raw.(name);
end

function str = asText(values)
    if ischar(values)
        str = {values};
    elseif isnumeric(values)
        str = arrayfun(@(v) sprintf('%g', v), values, 'UniformOutput', false);
    else
        str = values;
    end
end

function missing = isMissing(str)
    missing = cellfun(@(v) any(strcmpi(v, {'', 'NA', 'NaN'})), str);
end
