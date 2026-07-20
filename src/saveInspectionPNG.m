function saveInspectionPNG(outDir, fieldList, inspectionPng)
% saveInspectionPNG  Save mean-phase and frame-diff curves as a labeled PNG.
% Uses getframe/frame2im to render with axes and legend, no display needed.
    try
        fig = figure('Visible','off','Position',[0 0 900 400]);
        hold on
        for s = 1:length(fieldList)
            load(fullfile(outDir, fieldList(s).name), 'retPhase');
            temp = mean(squeeze(mean(abs(retPhase), 1)));
            plot(temp, 'or', 'MarkerSize', 3)
            plot(temp - circshift(temp,1), 'og', 'MarkerSize', 3)
        end
        ylim([-3 3]); grid on
        xlabel('frame'); ylabel('mean |phase| (rad)')
        legend({'mean |phase|','frame diff'}, 'Location','northeast')
        title('Field inspection')
        frame = getframe(fig);
        imwrite(frame2im(frame), inspectionPng);
        close(fig);
    catch ME
        warning('saveInspectionPNG: %s', ME.message);
        try; close(fig); catch; end
    end
end
