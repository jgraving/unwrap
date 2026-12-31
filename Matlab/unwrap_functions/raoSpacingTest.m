function [U, p] = raoSpacingTest(y, simulations)
    % Rao's spacing test: are the headings y (radians) spaced as evenly as uniform
    % ones? U is in degrees. p is simulated, from 10,000 uniform samples by default.
    if nargin < 2; simulations = 10000; end
    n = numel(y);
    U = spacing(mod(y(:), 2*pi));
    null = spacing(2*pi*rand(n, simulations));
    p = (1 + sum(null >= U))/(simulations + 1);
end

function U = spacing(angles)
    angles = sort(angles, 1);
    gaps = [diff(angles, 1, 1); angles(1, :) + 2*pi - angles(end, :)];
    U = sum(abs(gaps - 2*pi/size(angles, 1)), 1)/2*180/pi;
end
