% Stage 3b: Tile Stitching v3 (per-tile reconstruction then stitch)
% Requires: spath (set by main.sh)
if ~exist('spath','var'), error('spath not set. Launch via main.sh'); end

[~, spath_name] = fileparts(strtrim(spath));
if isempty(spath_name), [~, spath_name] = fileparts(fileparts(strtrim(spath))); end
log_file = fullfile(spath, strcat(spath_name, '.log'));
log_fid  = fopen(log_file, 'a');
log_msg  = @(msg) fprintf(log_fid, '[%s] %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), msg);

log_msg('=== Stage 3b: Tile Stitching v3 started ===');
stage_t0 = tic;

frDir      = fullfile(spath, 'field_retrieval');
sampleList = dir(fullfile(frDir, 'Field*mesh*rev2.mat'));
log_msg(sprintf('Found %d field files', length(sampleList)));

for sampleNum = 1:length(sampleList)
    log_msg(sprintf('Processing sample %d/%d: %s', sampleNum, length(sampleList), sampleList(sampleNum).name));
    sample_t0 = tic;
    load(fullfile(frDir, sampleList(sampleNum).name));
    [~, ~, frame] = size(retPhase);

    f_dx2 = f_dx - mean(f_dx(:));
    f_dy2 = f_dy - mean(f_dy(:));
    original_size = xSize;

    excludeFrame = [];
    temp = mean(squeeze(mean(abs(retPhase),1)));
    excludeFrame = [excludeFrame, find(abs(temp) > 1.5)];
    temp = temp - circshift(temp,1);
    excludeFrame = [excludeFrame, find(abs(temp) > 0.1)];
    for kkk = 1:frame
        p2 = squeeze(retPhase(:,:,kkk));
        if sum(isnan(p2(:)))
            excludeFrame = [excludeFrame, kkk];
        end
    end
    excludeFrame = unique(sort(excludeFrame));

    n_m = 1.337;
    n_s = 1.337 + 0.04;

    [imgH, imgW, ~] = size(retPhase);
    numTilesX = 2;
    numTilesY = 2;
    baseW = 2 * floor(imgW / numTilesX / 2);
    baseH = 2 * floor(imgH / numTilesY / 2);
    overlapRatio = 0.0;
    tileW   = 2 * round((baseW * (1 + overlapRatio)) / 2);
    tileH   = 2 * round((baseH * (1 + overlapRatio)) / 2);
    strideX = baseW;
    strideY = baseH;

    phaseTiles     = {};
    amplitudeTiles = {};
    tileNum        = 1;
    for row = 0:(numTilesY - 1)
        for col = 0:(numTilesX - 1)
            x_start = col * strideX + 1;
            y_start = row * strideY + 1;
            x_end   = min(x_start + tileW - 1, imgW);
            y_end   = min(y_start + tileH - 1, imgH);
            x_start = max(1, x_end - tileW + 1);
            y_start = max(1, y_end - tileH + 1);
            phaseTiles{tileNum}     = retPhase(y_start:y_end, x_start:x_end, :);
            amplitudeTiles{tileNum} = retAmplitude(y_start:y_end, x_start:x_end, :);
            tileNum = tileNum + 1;
        end
    end

    log_msg(sprintf('  Split into %d tiles (%dx%d px each)', length(phaseTiles), tileH, tileW));
    ReconimgTiles = {};

    for mm = 1:length(phaseTiles)
        log_msg(sprintf('  Tile %d/%d: ODTReconstruction + ODTIteration', mm, length(phaseTiles)));
        tile_t0      = tic;
        retPhase2    = phaseTiles{mm};
        retAmplitude2 = amplitudeTiles{mm};

        [xx, yy, frame] = size(retPhase);
        [xx2, yy2, ~]   = size(retPhase2);

        crop_size   = imgH;
        ZP          = round(1.2*xx2/2)*2;
        crop_factor = crop_size / original_size;
        res2        = res / crop_factor;
        padd_factor  = ZP / xx;
        padd_factor2 = ZP / xx2;
        kres        = 1 / (res*ZP) * crop_factor;
        f_dx3 = f_dx2 * padd_factor; f_dy3 = f_dy2 * padd_factor;
        k0_x  = kres * f_dx3;
        k0_y  = kres * f_dy3;
        k0    = 1 / lambda;
        k0_z  = real(sqrt((n_m*k0)^2 - (k0_x).^2 - (k0_y).^2));
        ZP2   = round(512*1.0/2)*2;
        ZP3   = round(256*1.0/2)*2;
        res3  = res2 * ZP / ZP2;
        res4  = res2 * ZP / ZP3;
        frameList = 1:frame;
        frameList(excludeFrame) = [];
        IterNum   = 10;
        TomoParam = struct('n_m',n_m,'ZP',ZP,'ZP2',ZP2,'ZP3',ZP3,'xx',xx2,'yy',yy2,...
            'f_dx2',f_dx3,'f_dy2',f_dy3,'NA',NA,'lambda',lambda,...
            'k0',k0,'k0_x',k0_x,'k0_y',k0_y,'k0_z',k0_z,'kres',kres,'frameList',frameList,...
            'res2',res2,'res3',res3,'res4',res4);

        t1 = tic; [Reconimg, ORytov] = ODTReconstruction_scale(retAmplitude2, retPhase2, TomoParam);
        log_msg(sprintf('  Tile %d ODTReconstruction done in %.1f s', mm, toc(t1)));
        t2 = tic; Reconimg = ODTIteration(gpuArray(Reconimg), ORytov, TomoParam, IterNum);
        log_msg(sprintf('  Tile %d ODTIteration done in %.1f s', mm, toc(t2)));

        ZP4 = round(size(Reconimg,1) / (2*padd_factor2));
        ZP5 = round(size(Reconimg,3) / (4*padd_factor2));
        Reconimg = real(Reconimg(end/2-ZP4+1:end/2+ZP4, end/2-ZP4+1:end/2+ZP4, end/2-ZP5+1:end/2+ZP5));
        ReconimgTiles{mm} = Reconimg;
        log_msg(sprintf('  Tile %d/%d done in %.1f s', mm, length(phaseTiles), toc(tile_t0)));
    end

    tileH2      = size(ReconimgTiles{1}, 1);
    tileW2      = size(ReconimgTiles{1}, 2);
    numChannels = size(ReconimgTiles{1}, 3);
    stitchedImage = zeros(numTilesX * tileH2, numTilesY * tileW2, numChannels, 'like', ReconimgTiles{1});
    tileIdx = 1;
    for row = 0:(numTilesX - 1)
        for col = 0:(numTilesY - 1)
            yStart = row * tileH2 + 1;
            yEnd   = (row + 1) * tileH2;
            xStart = col * tileW2 + 1;
            xEnd   = (col + 1) * tileW2;
            stitchedImage(yStart:yEnd, xStart:xEnd, :) = ReconimgTiles{tileIdx};
            tileIdx = tileIdx + 1;
        end
    end

    ZP4 = round(size(stitchedImage,1));
    ZP5 = round(size(stitchedImage,3));
    figure(1),
    subplot(221), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(stitchedImage(end/2+0,:,:))))', [1.337-0.005 n_s]), axis image, colorbar
    subplot(222), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(stitchedImage(:,end/2+0,:))))', [1.337-0.005 n_s]), axis image, colorbar
    subplot(223), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3,  real(squeeze(stitchedImage(:,:,end/2+1))),   [1.337-0.005 n_s]), axis image, colorbar
    subplot(224), imagesc(max(real(stitchedImage(:,:,end/2-end/4:end/2+end/4)),[],3), [1.337-0.005 n_s]), axis image, axis off
    colormap('jet')
    fileName = strcat('Tomogram_', sampleList(sampleNum).name, '_v3');
    save(fullfile(frDir, strcat(fileName, '.mat')), 'stitchedImage', 'res3', 'res4', 'lambda');
    print('-dpng', fullfile(frDir, strcat(fileName, '.png')))
    clf
    log_msg(sprintf('Sample %d/%d done in %.1f s -> %s', sampleNum, length(sampleList), toc(sample_t0), fileName));
end

% Stitch the per-sample v3 tomograms into one canvas
log_msg('Starting global stitch of per-sample v3 tomograms');
tomoList2 = dir(fullfile(frDir, strcat('Tomogram_Field_sample', sprintf('%03d',1), '_meshScan*.mat_v3.mat')));
load(fullfile(frDir, tomoList2(1).name));

n_m = 1.337;
n_s = 1.372;

tile_rows = sqrt(length(tomoList2));
tile_cols = sqrt(length(tomoList2));
tiles = cell(tile_rows, tile_cols);
idx   = 1;
for r = 1:tile_rows
    for c = 1:tile_cols
        if mod(r,2) == 1
            col = tile_cols - c + 1;
        else
            col = c;
        end
        load(fullfile(frDir, tomoList2(idx).name));
        tiles{r,col} = max(stitchedImage(:,:,end/2-end/4:end/2+end/4), [], 3);
        idx = idx + 1;
    end
end

tile_size = size(stitchedImage);
positions = zeros(tile_rows, tile_cols, 2);
positions(1,1,:) = [1, 1];

for r = 1:tile_rows
    for c = 1:tile_cols
        if r == 1 && c == 1
            continue
        end
        if c > 1
            ref  = tiles{r, c-1};
            curr = tiles{r, c};
            corrVal = xcorr2(gradient(ref), gradient(curr));
            corrVal(end/2-tile_size(1)/2:end/2+tile_size(1)/2, end/2-tile_size(2)/2:end/2+tile_size(2)/2) = 0;
            [~, imax]      = max(abs(corrVal(:)));
            [ypeak, xpeak] = ind2sub(size(corrVal), imax);
            corr_offset    = [ypeak - size(ref,1), xpeak - size(ref,2)];
            ref_pos        = squeeze(positions(r, c-1, :))';
            new_pos        = ref_pos + corr_offset;
        else
            ref  = tiles{r-1, c};
            curr = tiles{r, c};
        corrVal = xcorr2(gradient(ref), gradient(curr));
        corrVal(end/2-tile_size(1)/2:end/2+tile_size(1)/2, end/2-tile_size(2)/2:end/2+tile_size(2)/2) = 0;
            [~, imax]      = max(abs(corrVal(:)));
            [ypeak, xpeak] = ind2sub(size(corrVal), imax);
            corr_offset    = [ypeak - size(ref,1), xpeak - size(ref,2)];
            ref_pos        = squeeze(positions(r-1, c, :))';
            new_pos        = ref_pos + corr_offset;
        end
        positions(r, c, :) = new_pos;
    end
end

min_y = min(positions(:,:,1), [], 'all');
min_x = min(positions(:,:,2), [], 'all');
positions(:,:,1) = positions(:,:,1) - min_y + 1;
positions(:,:,2) = positions(:,:,2) - min_x + 1;
max_y    = max(positions(:,:,1), [], 'all') + tile_size(1);
max_x    = max(positions(:,:,2), [], 'all') + tile_size(2);
stitched = zeros(max_y, max_x, 'like', tiles{1,1});

for r = 1:tile_rows
    for c = 1:tile_cols
        y    = round(positions(r,c,1));
        x    = round(positions(r,c,2));
        tile = tiles{r,c};
        stitched(y:y+tile_size(1)-1, x:x+tile_size(2)-1) = tile;
    end
end

ZP4 = round(size(stitched,1));
ZP5 = round(size(stitched,3));
figure, imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3, conv2(stitched, fspecial('disk',1), 'same'), [n_m n_s]), axis image
xlabel('\mum'); ylabel('\mum');

log_msg('Saving stitched_Tomogram_v3.mat');
save(fullfile(frDir, 'stitched_Tomogram_v3.mat'), 'stitched', 'res3', 'res4');
log_msg(sprintf('=== Stage 3b: Tile Stitching v3 finished in %.1f s ===', toc(stage_t0)));
fclose(log_fid);
