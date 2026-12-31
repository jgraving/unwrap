function d = batData(dataFile)
    % Bearings of the flight steps of the bat example, relative to the
    % direction to the goal. Reads dataFile, and downloads it from
    % jgraving/unwrap-data if it is missing. d has the fields
    %  y          bearings, radians, clockwise from the goal, sorted by bat
    %  bat        number of the bat (1 to J) of each step
    %  J          number of bats
    %  treatment  number of the treatment (1 to 4) of each bat
    %  names      names of the treatments, the control first
    fetchStudyData(dataFile, 'bat_homing/bat_homing_steps.csv');
    raw = readData(dataFile);
    d.names = {'control', 'eye cover', '+ magnet', '+ anosmia'};
    d.y = raw.heading;
    [~, first, bat] = unique(raw.individual);
    d.bat = bat(:);
    d.J = max(d.bat);
    [~, treatment] = ismember(raw.treatment(first), d.names);
    d.treatment = treatment(:);
end
