function [lp, grad] = periwinkleLogPosterior(theta, y, xc)
    % Log posterior and gradient of a circular regression:
    %
    %  y ~ vonMises(b0 + b1*xc, kappa)
    %  b0 ~ uniform on the circle    b1 ~ Normal(0, 2.74)
    %  kappa ~ HalfStudentT(4, 0, 1)
    %
    % y are directions in radians and xc is the centred predictor.
    % theta = [b0; b1; log(kappa)]. The priors are those of the Python
    % notebook (defaults of Bambi).
    slopeSD = 2.7435;
    kappa = exp(theta(3));
    d = y - theta(1) - theta(2)*xc;
    lp = sum(kappa*cos(d) - log(2*pi) - logBesselI0(kappa)) ...
        - 0.5*(theta(2)/slopeSD)^2 - 2.5*log(1 + kappa^2/4) + theta(3);
    grad = [sum(kappa*sin(d))
            sum(kappa*sin(d).*xc) - theta(2)/slopeSD^2
            kappa*sum(cos(d) - A1(kappa)) - 5*kappa^2/(4 + kappa^2) + 1];
end
