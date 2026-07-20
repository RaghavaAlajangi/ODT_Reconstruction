function saveFieldPNG(retPhase, nFrames, pngOut)
% saveFieldPNG  Save diagnostic PNG: 6 phase panels + kymograph strip.
% Uses getframe/frame2im to render with axes and colorbar, no display needed.
    try
        fig = figure('Visible','off','Position',[0 0 1400 900]);
        for kk = 1:6
            subplot(3,3,kk)
            imagesc(squeeze(retPhase(:,:,round(nFrames/6*kk))), [-3 3])
            axis image; axis off; colorbar
            title(sprintf('frame %d', round(nFrames/6*kk)), 'FontSize',8)
        end
        subplot(3,3,[7 9])
        imagesc(squeeze(retPhase(:,end/2,:)), [-3 3])
        axis tight; colorbar
        xlabel('frame'); ylabel('y (px)')
        colormap(fig, jet)
        frame = getframe(fig);
        imwrite(frame2im(frame), pngOut);
        close(fig);
    catch ME
        warning('saveFieldPNG: %s', ME.message);
        try; close(fig); catch; end
    end
end
