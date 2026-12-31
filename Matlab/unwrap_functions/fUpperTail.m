function p = fUpperTail(F, d1, d2)
    % Probability above F in an F distribution with d1 and d2 degrees of freedom
    p = betainc(d2/(d2 + d1*F), d2/2, d1/2);
end
