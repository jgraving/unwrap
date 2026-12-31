function y = splitChains(x)
    % Each chain (column of x) as two chains, its first and its second half
    half = floor(size(x, 1)/2);
    y = [x(1:half, :), x(end - half + 1:end, :)];
end
