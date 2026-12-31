function fetchStudyData(dataFile, source)
    % Download a file of jgraving/unwrap-data (source is its path there) to
    % dataFile, unless dataFile exists. The version is fixed.
    if exist(dataFile, 'file'); return; end
    url = ['https://raw.githubusercontent.com/jgraving/unwrap-data/' ...
        'e210961a6b501f1133985446cecdd37aeae75c76/' source];
    fprintf('Downloading %s\n', url);
    if exist('websave', 'file')
        websave(dataFile, url);
    else
        urlwrite(url, dataFile); % GNU Octave
    end
end
