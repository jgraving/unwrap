function [U2, p] = watsonU2Test(a, b)
    % Watson's U2 test: do two groups of headings (radians) come from the same
    % distribution? p is from the asymptotic distribution of U2.
    n = numel(a); m = numel(b);
    [~, order] = sort(mod([a(:); b(:)], 2*pi));
    fromA = order <= n;
    d = cumsum(fromA)/n - cumsum(~fromA)/m;
    U2 = n*m/(n + m)^2*sum((d - mean(d)).^2);
    k = 1:50;
    p = min(1, max(0, 2*sum((-1).^(k - 1).*exp(-2*(k*pi).^2*U2))));
end
