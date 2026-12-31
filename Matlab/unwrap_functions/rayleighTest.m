function [z, p] = rayleighTest(y)
    % Rayleigh test: are the headings y (radians) uniform? With the approximation
    % of p by Zar (2010), as circ_rtest in CircStat.
    n = numel(y);
    R = n*abs(mean(exp(1i*y(:))));
    z = R^2/n;
    p = min(1, exp(sqrt(1 + 4*n + 4*(n^2 - R^2)) - (1 + 2*n)));
end
