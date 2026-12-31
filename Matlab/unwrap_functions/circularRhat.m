function rhat = circularRhat(x)
    % R-hat of a direction, as circular_rhat in Python. The draws of all chains
    % are centred on their common circular mean and wrapped, so chains that
    % differ by full turns agree, and chains with different directions do not.
    % x holds the draws in radians, draws x chains.
    rhat = rankRhat(wrapPi(x - circMean(x(:))));
end
