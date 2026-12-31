function [F, p] = hotellingTest(vectors)
    % Hotelling test: is the average of these vectors zero? vectors are complex
    % numbers, one per individual, such as the mean of exp(1i*y) of its headings y.
    xy = [real(vectors(:)), imag(vectors(:))];
    n = size(xy, 1);
    m = mean(xy)';
    T2 = n*(m'*(cov(xy)\m));
    F = (n - 2)/(2*(n - 1))*T2;
    p = fUpperTail(F, 2, n - 2);
end
