function [rho, p] = circularLinearCorrelation(y, x)
    % Correlation between directions y (radians) and numbers x, as circ_corrcl in
    % CircStat
    pair = @(u, v) sum((u - mean(u)).*(v - mean(v)))/sqrt(sum((u - mean(u)).^2)*sum((v - mean(v)).^2));
    c = cos(y(:)); s = sin(y(:)); x = x(:);
    xc = pair(x, c); xs = pair(x, s); cs = pair(c, s);
    rho2 = (xc^2 + xs^2 - 2*xc*xs*cs)/(1 - cs^2);
    rho = sqrt(rho2);
    p = exp(-numel(y)*rho2/2); % upper tail of a chi-squared with 2 degrees of freedom
end
