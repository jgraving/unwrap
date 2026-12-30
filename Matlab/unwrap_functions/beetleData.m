function d = beetleData(dataFile)
    % Exit directions of dung beetles with a floodlight off and on
    % (Foster et al. 2021, https://doi.org/10.1016/j.cub.2021.06.038).
    % Reads dataFile, and downloads it from jgraving/unwrap-data if it is missing.
    %
    %  d.y           direction in radians, clockwise from north, in (-pi, pi]
    %  d.light       0 light off, 1 light on
    %  d.individual  number of the beetle
    fetchStudyData(dataFile, 'beetle_light_pollution/SecurityLightBergsig.txt');
    fid = fopen(dataFile, 'r');
    columns = textscan(fid, '%s %f %f %s', 'Delimiter', '\t', 'HeaderLines', 1);
    fclose(fid);
    heading = str2double(columns{4}); % NaN where a direction is missing
    keep = ~isnan(heading);
    d.y = wrapPi(heading(keep)*pi/180);
    light = ~cellfun(@isempty, regexp(columns{1}, 'ON$'));
    d.light = double(light(keep));
    d.individual = columns{2}(keep);
    d.J = max(d.individual);
end
