function [rho, p] = circularCircularCorrelation(a, b)
    % Correlation between two directions (radians), as circ_corrcc in CircStat
    sa = sin(a(:) - circMean(a(:))); sb = sin(b(:) - circMean(b(:)));
    rho = sum(sa.*sb)/sqrt(sum(sa.^2)*sum(sb.^2));
    z = rho*sqrt(numel(a)*mean(sa.^2)*mean(sb.^2)/mean(sa.^2.*sb.^2));
    p = erfc(abs(z)/sqrt(2));
end
