function printTests(rows)
    % Table of test results. Each row of the cell array rows is
    % {name, statistic, p}.
    fprintf('\n%-58s %9s   %s\n', 'Test', 'Statistic', 'p');
    for i = 1:size(rows, 1)
        if rows{i, 3} < 0.001; p = '< 0.001'; else; p = sprintf('%.3f', rows{i, 3}); end
        fprintf('%-58s %9.2f   %s\n', rows{i, 1}, rows{i, 2}, p);
    end
end
