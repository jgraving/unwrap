function ix = directionsParameters(J, K)
    % Position of each parameter of directionsLogPosterior in theta, for J
    % individuals with K directions (1 or 2). direction and z are J x K.
    sizes = {'mu0', [K 1]; 'direction', [J K]; 'logKappaMu', [K 1]; ...
        'a0', [K 1]; 'logSdA', [K 1]; 'z', [J K]; ...
        'b0', [K - 1, 1]; 'logSdB', [K - 1, 1]; 'zB', [J*(K - 1), 1]};
    last = 0;
    for i = 1:size(sizes, 1)
        n = prod(sizes{i, 2});
        ix.(sizes{i, 1}) = reshape(last + (1:n), sizes{i, 2});
        last = last + n;
    end
    ix.total = last;
end
