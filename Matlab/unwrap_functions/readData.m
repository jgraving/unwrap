function data = readData(dataFile)
    % Read a CSV file whose first line holds the column names. Returns a struct
    % with one field per column: numbers (NaN where a value is missing), or a
    % cell array of text if a column holds any other text.
    str = fileread(dataFile);
    if ~isempty(str) && double(str(1)) == 65279; str(1) = []; end % byte order mark
    str = strrep(str, char([239 187 191]), '');
    lines = regexp(str, '\r\n|\n|\r', 'split');
    lines = lines(~cellfun(@(l) isempty(strtrim(l)), lines));
    cells = cellfun(@splitLine, lines(:), 'UniformOutput', false);
    header = cells{1};
    numColumns = numel(header);
    wrong = find(cellfun(@numel, cells) ~= numColumns, 1);
    if ~isempty(wrong)
        error('Row %d of %s has %d values, but there are %d column names.', ...
            wrong, dataFile, numel(cells{wrong}), numColumns);
    end
    cells = vertcat(cells{2:end});
    data = struct();
    for c = 1:numColumns
        column = strtrim(cells(:, c));
        values = str2double(column);
        missing = cellfun(@(v) any(strcmpi(v, {'', 'NA', 'NaN'})), column);
        if all(missing | ~isnan(values)); column = values; end
        field = regexprep(strtrim(header{c}), '[^A-Za-z0-9_]', '_');
        if isempty(regexp(field, '^[A-Za-z]', 'once')); field = ['x' field]; end %#ok<AGROW>
        data.(field) = column;
    end
end

function values = splitLine(line)
    % Values between commas. Quoted values may contain commas.
    quoted = mod(cumsum(line == '"'), 2) == 1;
    ends = [0, find(line == ',' & ~quoted), numel(line) + 1];
    values = cell(1, numel(ends) - 1);
    for i = 1:numel(values)
        values{i} = strrep(line(ends(i) + 1:ends(i + 1) - 1), '"', '');
    end
end
