function ix = batParameters(J)
    % Position of each parameter of batLogPosterior in theta, for J bats
    sizes = {'mu0', 1; 'muTreatment', 3; 'direction', J; 'logKappaMu', 1; ...
        'a0', 1; 'aTreatment', 3; 'logSdA', 1; 'zA', J; ...
        'b0', 1; 'bTreatment', 3; 'logSdB', 1; 'zB', J};
    last = 0;
    for i = 1:size(sizes, 1)
        ix.(sizes{i, 1}) = last + (1:sizes{i, 2})';
        last = last + sizes{i, 2};
    end
    ix.total = last;
end
