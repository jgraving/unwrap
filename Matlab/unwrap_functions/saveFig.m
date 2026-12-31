function saveFig(doSave, figDir, name)
    % Save the current figure as a PNG if doSave is true
    if doSave
        print(gcf, fullfile(figDir, [name '.png']), '-dpng', '-r150');
    end
end
