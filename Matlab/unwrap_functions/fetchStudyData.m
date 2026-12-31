function fetchStudyData(dataFile, source)
    % Download a file of jgraving/unwrap-data (source is its path there) to
    % dataFile, unless dataFile exists. The version is fixed.
    if exist(dataFile, 'file'); return; end
    url = ['https://raw.githubusercontent.com/jgraving/unwrap-data/' ...
        '70371da0d86fe62d3ae6e6e0ac89f89e9c610056/' source];
    fprintf('Downloading %s\n', url);
    if exist('websave', 'file')
        websave(dataFile, url);
    else
        urlwrite(url, dataFile); % GNU Octave
    end
end
