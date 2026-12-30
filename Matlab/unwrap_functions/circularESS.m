function ess = circularESS(x, kind)
    % Effective sample size of a direction, as circular_ess in Python: that of
    % the draws centred on their circular mean and wrapped. x holds the draws in
    % radians, draws x chains. kind is as in effectiveSampleSize.
    if nargin < 2; kind = 'bulk'; end
    ess = effectiveSampleSize(wrapPi(x - circMean(x(:))), kind);
end
