function ix = beetleParameters(J)
    % Positions of the parameters of beetleLogPosterior for J individuals
    ix.mOn = 1;
    ix.mOff = 1 + (1:J)';
    ix.b = 1 + J + (1:J)';
    ix.logKappaMu = 2 + 2*J;
    ix.a0 = 3 + 2*J;
    ix.a1 = 4 + 2*J;
    ix.logSd = 4 + 2*J + (1:2)';
    ix.z0 = 6 + 2*J + (1:J)';
    ix.z1 = 6 + 3*J + (1:J)';
    ix.total = 6 + 4*J;
end
