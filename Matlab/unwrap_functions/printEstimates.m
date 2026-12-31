function printEstimates(rows)
    % Table of posterior means and 90% highest density intervals.
    % Each row of the cell array rows is {name, draws, kind}. kind is
    %  'number'     an ordinary number
    %  'direction'  radians, printed in degrees from 0 to 360
    %  'rotation'       radians, a change of direction, printed in degrees with a sign
    %  'clock'      time of day in hours, printed as hh:mm
    % Directions and times are summarised on the circle.
    fprintf('\n%-58s %8s   %s\n', 'Parameter', 'Mean', '90% HDI');
    for i = 1:size(rows, 1)
        x = rows{i, 2}(:);
        switch rows{i, 3}
            case 'direction'
                x = unwrapCircular(x);
                show = @(v) sprintf('%.0f', mod(v*180/pi, 360));
            case 'rotation'
                x = unwrapCircular(x);
                show = @(v) sprintf('%+.0f', v*180/pi);
            case 'clock'
                x = unwrapCircular(x*pi/12)*12/pi;
                show = @clockTime;
            otherwise
                show = @(v) sprintf('%.2f', v);
        end
        [low, high] = shortestInterval(x, 0.90);
        fprintf('%-58s %8s   %s to %s\n', rows{i, 1}, show(mean(x)), show(low), show(high));
    end
end

function str = clockTime(hours)
    minutes = mod(round(hours*60), 24*60);
    str = sprintf('%02d:%02d', floor(minutes/60), mod(minutes, 60));
end
