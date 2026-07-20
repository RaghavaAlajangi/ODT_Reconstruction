function saveTomogramPNG(Reconimg, n_s, pngOut)
% saveTomogramPNG  Save diagnostic PNG of tomogram slices with axes and colorbar.
% Uses getframe/frame2im to render with labels, no display needed.
    try
        clim = [1.337-0.005, n_s];
        ZP4  = size(Reconimg,1);
        ZP5  = size(Reconimg,3);

        fig = figure('Visible','off','Position',[0 0 1200 900]);
        subplot(2,2,1)
        imagesc(real(squeeze(Reconimg(end/2,:,:)))', clim)
        axis image; colorbar; title('XZ slice')
        xlabel('x (px)'); ylabel('z (px)')

        subplot(2,2,2)
        imagesc(real(squeeze(Reconimg(:,end/2,:)))', clim)
        axis image; colorbar; title('YZ slice')
        xlabel('y (px)'); ylabel('z (px)')

        subplot(2,2,3)
        imagesc(real(squeeze(Reconimg(:,:,end/2+1))), clim)
        axis image; colorbar; title('XY slice')
        xlabel('x (px)'); ylabel('y (px)')

        subplot(2,2,4)
        imagesc(max(real(Reconimg),[],3), clim)
        axis image; axis off; colorbar; title('MIP (z)')

        colormap(fig, jet)
        frame = getframe(fig);
        imwrite(frame2im(frame), pngOut);
        close(fig);
    catch ME
        warning('saveTomogramPNG: %s', ME.message);
        try; close(fig); catch; end
    end
end
