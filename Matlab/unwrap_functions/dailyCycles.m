function X = dailyCycles(hour, spring)
    % Predictors of the bear model: a 24-hour and a 12-hour cycle, spring, and
    % spring times each cycle. A cosine and a sine term together describe a
    % cycle with any time of its peak.
    a = 2*pi*hour(:)/24;
    cycles = [cos(a), sin(a), cos(2*a), sin(2*a)];
    spring = spring(:).*ones(numel(a), 1);
    X = [cycles, spring, spring.*cycles];
end
