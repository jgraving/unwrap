function [F, p] = watsonWilliamsTest(a, b)
    % Watson-Williams test: do two groups of headings (radians) with the same
    % concentration have the same mean direction? As circ_wwtest in CircStat.
    n = numel(a) + numel(b);
    R = @(y) abs(sum(exp(1i*y(:))));
    separate = R(a) + R(b);
    together = R([a(:); b(:)]);
    kappa = fzero(@(k) A1(k) - separate/n, [1e-9 1e6]);
    F = (1 + 3/(8*kappa))*(n - 2)*(separate - together)/(n - separate);
    p = fUpperTail(F, 1, n - 2);
end
