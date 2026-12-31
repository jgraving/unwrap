function names = numberedNames(format, n)
    % Names with the numbers 1 to n, such as numberedNames('b_ID%d', 3)
    names = arrayfun(@(i) sprintf(format, i), 1:n, 'UniformOutput', false);
end
