function saveExampleFigure(fig, figDir, name)
    % Write a figure as PNG (300 dpi) and PDF to the folder figDir
    if ~exist(figDir, 'dir'); mkdir(figDir); end
    print(fig, fullfile(figDir, [name '.png']), '-dpng', '-r300');
    print(fig, fullfile(figDir, [name '.pdf']), '-dpdf');
end
