function d = bearData(dataFile)
    % Hours with a black bear at 100 camera traps, by hour of the day and season
    % (Iannarilli et al. 2025, https://doi.org/10.1111/1365-2656.14213).
    % Reads dataFile, and downloads it from jgraving/unwrap-data if it is missing.
    %
    %  d.success, d.trials  hours with a bear, and all hours of recording
    %  d.hour               hour of the day, 0 to 23
    %  d.spring             1 spring, 0 autumn
    %  d.site               number of the camera site
    fetchStudyData(dataFile, 'bear_activity/occasions_cbind_Ursus_americanus_seasons.csv');
    fid = fopen(dataFile, 'r');
    columns = textscan(fid, '%s %s %f %s %f %f', 'Delimiter', ',', 'HeaderLines', 1);
    fclose(fid);
    d.hour = columns{3};
    d.spring = double(strcmp(strrep(columns{4}, '"', ''), 'S'));
    d.success = columns{5};
    d.trials = columns{5} + columns{6};
    [~, ~, site] = unique(columns{2});
    d.site = site(:);
    d.J = max(d.site);
end
