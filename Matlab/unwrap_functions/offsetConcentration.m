function kappaMu = offsetConcentration(theta, m, gI)
    % Concentration of the individual directions of group gI of a model of
    % makeModel. theta is one parameter vector, or draws x parameters.
    if ~isnan(m.groups(gI).kappaFixed)
        kappaMu = m.groups(gI).kappaFixed;
        return
    end
    if size(theta, 2) == 1; theta = theta'; end
    kappaMu = softplus(theta(:, m.iSkm)*m.groups(gI).skmCoef(:));
end
