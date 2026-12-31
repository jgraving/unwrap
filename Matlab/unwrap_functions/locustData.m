function d = locustData(dataFile)
    % Headings of the steps of the locust decision example. Reads dataFile, and
    % downloads it from jgraving/unwrap-data if it is missing. d has the fields
    %  y           headings, radians: 0 is the direction in which the two virtual
    %              groups march, and the groups are at about -pi/2 and pi/2
    %  individual  number of the locust (1 to J) of each step
    %  J           number of locusts
    fetchStudyData(dataFile, 'locust_decision/locust_decision_steps.csv');
    raw = readData(dataFile);
    d.y = raw.heading;
    [~, ~, individual] = unique(raw.individual);
    d.individual = individual(:);
    d.J = max(d.individual);
end
