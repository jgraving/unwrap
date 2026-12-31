function circArrow(ax, mu, rho, colr, lw)
    % Arrow from the centre to the mean vector with direction mu and length rho
    head = min(0.16, 0.6*rho);
    along = [sin(mu) cos(mu)]; across = [cos(mu) -sin(mu)];
    tip = rho*along; base = (rho - head)*along;
    plot(ax, [0 base(1)], [0 base(2)], '-', 'Color', colr, 'LineWidth', lw);
    width = (0.3 + 0.05*lw)*head;
    corners = [tip; base + width*across; base - width*across];
    patch(ax, corners(:, 1), corners(:, 2), colr, 'EdgeColor', colr);
end
