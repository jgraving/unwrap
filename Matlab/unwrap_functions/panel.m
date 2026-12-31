function ax = panel(rows, cols, i, margin)
    % Axes number i of a grid that fills the figure, counted along the rows. As
    % subplot, with less space between the panels. margin is the share of a panel
    % left free on each side, 0.25 where an axis needs room for its labels.
    if nargin < 4; margin = 0.02; end
    row = ceil(i/cols);
    col = i - (row - 1)*cols;
    width = 1/cols; height = 1/rows;
    ax = axes('Position', [(col - 1 + margin)*width, 1 - (row - margin/2)*height, ...
        (1 - 1.5*margin)*width, (1 - margin/2)*height - 0.09]);
end
