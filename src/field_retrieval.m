% Stage 1: Field Retrieval  (GPU-accelerated + parallel sample processing)
% Requires: spath (set by main.sh)
if ~exist('spath','var'), error('spath not set. Launch via main.sh'); end

[~, spath_name] = fileparts(strtrim(spath));
if isempty(spath_name), [~, spath_name] = fileparts(fileparts(strtrim(spath))); end
log_file = fullfile(spath, strcat(spath_name, '.log'));
log_fid  = fopen(log_file, 'a');
log_msg  = @(msg) fprintf(log_fid, '[%s] %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), msg);

log_msg('=== Stage 1: Field Retrieval started ===');
stage_t0 = tic;

% ── GPU availability ──────────────────────────────────────────────────────────
use_gpu = (gpuDeviceCount > 0);
if use_gpu
    gd = gpuDevice(1);
    log_msg(sprintf('GPU detected: %s (%.1f GB free)', gd.Name, gd.AvailableMemory/1e9));
else
    log_msg('WARNING: No GPU found – running on CPU only');
end

% ── Parallel pool ─────────────────────────────────────────────────────────────
% Workers are used for per-sample parallelism (outer loop).
% Each worker runs GPU ops on the same device (single-GPU HPC node).
num_workers = str2double(getenv('SLURM_CPUS_PER_TASK'));
if isnan(num_workers) || num_workers < 1, num_workers = 4; end
if isempty(gcp('nocreate'))
    parpool('local', num_workers);
    log_msg(sprintf('Parallel pool started: %d workers', num_workers));
end

outDir = fullfile(spath, 'field_retrieval');
if ~exist(outDir, 'dir'), mkdir(outDir); end

bglist = dir(fullfile(spath, 'bg*_Tomog.mat'));
log_msg(sprintf('Loading background files (%d found)', length(bglist)));

% ── Background: determine carrier frequency ───────────────────────────────────
load(fullfile(spath, bglist(1).name));        % loads tomogMap
ii  = size(tomogMap, 1);                      % image side length
ZP  = ii;
r   = round(ZP * res * NA / lambda) + 20;
yr  = r;
nBg = size(tomogMap, 3);

% Vectorised carrier-frequency detection over all bg frames
f_dx_bg = zeros(nBg, 1);
f_dy_bg = zeros(nBg, 1);
for bgNum = 1:nBg
    img  = double(squeeze(tomogMap(:,:,bgNum)));
    Fimg = fftshift(fft2(img)) / (ii * ii);
    col_range = round(ii*0.01):round(ii*0.49);
    [f_dx_bg(bgNum), f_dy_bg(bgNum)] = find(Fimg == max(max(Fimg(:, col_range))), 1);
end
mi = round(f_dx_bg(49) - ii/2 - 1);
mj = round(f_dy_bg(49) - ii/2 - 1);

% Precompute masks (CPU; small memory cost)
c1mask = ~(mk_ellipse(r-20, yr-20, ZP, ZP));
c3mask = circshift(c1mask, [mi mj]);

% ── Background complex fields ─────────────────────────────────────────────────
% Batch all bg frames into a 3-D GPU array to run all FFTs in one pagefun call.
cropSz = round(2*r);
rowIdx = ii/2-r+1 : ii/2+r;
colIdx = ii/2-r+1 : ii/2+r;

tomogBg = double(tomogMap);           % [ii x ii x nBg]
if use_gpu
    tomogBg_g  = gpuArray(tomogBg);
    c3mask_g   = gpuArray(double(c3mask));
    % pagefun applies fft2 to each page (3-D slice along dim 3)
    Fbg_g = pagefun(@fft2, tomogBg_g) / (ii * ii);
    Fbg_g = pagefun(@fftshift, Fbg_g);   % MATLAB >= R2021b supports pagefun+fftshift via arrayfun workaround
    % Fallback: fftshift is not directly supported in pagefun; apply per slice
    % Use a simple loop on GPU — still faster than CPU due to GPU fft2
    Fbg_g = zeros(ii, ii, nBg, 'like', gpuArray(single(1)));
    for bgNum = 1:nBg
        slc   = gpuArray(double(squeeze(tomogMap(:,:,bgNum))));
        Fslc  = fftshift(fft2(slc)) / (ii * ii);
        Fslc  = Fslc .* c3mask_g;
        Fslc  = circshift(Fslc, -[round(mi) round(mj)]);
        Fslc  = Fslc(rowIdx, colIdx);
        Fslc  = ifft2(ifftshift(Fslc)) * (cropSz^2);
        Fbg_g(:,:,bgNum) = Fslc;
    end
    Fbg = gather(Fbg_g);   % pull back to CPU (kept for CPU fallback in inner loop)
else
    Fbg = zeros(cropSz, cropSz, nBg, 'single');
    for bgNum = 1:nBg
        img  = double(squeeze(tomogMap(:,:,bgNum)));
        Fimg = fftshift(fft2(img)) / (ii * ii);
        Fimg = Fimg .* c3mask;
        Fimg = circshift(Fimg, -[round(mi) round(mj)]);
        Fimg = Fimg(rowIdx, colIdx);
        Fbg(:,:,bgNum) = ifft2(ifftshift(Fimg)) * (cropSz^2);
    end
end

clear tomogMap tomogBg;
log_msg('Background fields computed');

% ── Sample files ──────────────────────────────────────────────────────────────
sampleList = dir(fullfile(spath, 'sample*_Tomog.mat'));
nSamples   = length(sampleList);
log_msg(sprintf('Found %d sample files', nSamples));

patchSz   = cropSz - 4;    % after trimming 2 px each side
mi_r      = round(mi);
mj_r      = round(mj);

% Broadcast-safe copies for parfor (no handle/fid inside workers)
outDir_w   = outDir;
c3mask_w   = c3mask;
Fbg_w      = Fbg;

% Pre-declare file-level log buffers (parfor cannot call fid)
sampleLogs = cell(nSamples, 1);
sampleTimes = zeros(nSamples, 1);

parfor sampleNum = 1:nSamples   %#ok<PFBNS>
    s_t0   = tic;
    sFile  = sampleList(sampleNum).name;

    % Load this sample's tomogram
    S = load(fullfile(spath, sFile));
    tMap = S.tomogMap;
    nFrames = size(tMap, 3);

    retPhase     = zeros(patchSz, patchSz, nFrames, 'single');
    retAmplitude = zeros(patchSz, patchSz, nFrames, 'single');
    f_dx_s = zeros(nFrames, 1);
    f_dy_s = zeros(nFrames, 1);

    % Decide GPU use per worker (all share the same device on a 1-GPU node)
    wgpu = (gpuDeviceCount > 0);
    if wgpu
        c3m_g  = gpuArray(double(c3mask_w));
        Fbg_g2 = gpuArray(double(Fbg_w));
    end

    for iter = 1:nFrames
        img  = double(squeeze(tMap(:,:,iter)));

        % ── Carrier-frequency detection (CPU; find() not on GPU) ──────────
        Fimg_cpu = fftshift(fft2(img)) / (ii^2);
        col_range = round(ii*0.01):round(ii*0.49);
        [f_x, f_y] = find(Fimg_cpu == max(max(Fimg_cpu(:, col_range))), 1);
        f_dx_s(iter) = f_x;
        f_dy_s(iter) = f_y;

        % ── GPU-accelerated demodulation ──────────────────────────────────
        if wgpu
            Fimg = gpuArray(Fimg_cpu);
        else
            Fimg = Fimg_cpu;
        end

        Fimg = Fimg .* c3m_g;
        Fimg = circshift(Fimg, -[mi_r mj_r]);
        Fimg = Fimg(rowIdx, colIdx);
        Fimg = ifft2(ifftshift(Fimg)) * (cropSz^2);

        if wgpu
            bgSlice = Fbg_g2(:,:,iter);
        else
            bgSlice = Fbg_w(:,:,iter);
        end
        Fimg = Fimg ./ bgSlice;

        % Fine phase-tilt correction in Fourier domain
        FFimg = fftshift(fft2(Fimg));
        absFF = abs(FFimg);
        [tX, tY] = find(gather(absFF) == max(max(gather(absFF))), 1);
        tX = tX - size(FFimg,1)/2;
        tY = tY - size(FFimg,2)/2;
        Fimg = ifft2(ifftshift(circshift(FFimg, -[tX-1 tY-1])));
        Fimg = Fimg(3:end-2, 3:end-2);

        % Gather before CPU-only ops (unwrap2 is MEX)
        if wgpu
            Fimg_cpu2 = gather(Fimg);
        else
            Fimg_cpu2 = Fimg;
        end

        retAmplitude(:,:,iter) = single(abs(Fimg_cpu2));

        % ── Phase processing (CPU: MEX unwrap2 + morphological ops) ───────
        p  = PhiShift(unwrap2(double(angle(Fimg_cpu2))));
        [p, ~, ~] = phaseCompensation(p, 1);
        pp = p;
        tempThresh = p - imtophat(pp, strel('disk',150));
        tempThresh = mean(tempThresh(:)) + 1.0;
        p2Mask = pp > tempThresh(1);
        p2Mask = bwareaopen(p2Mask, 100);
        p2Mask = ~imdilate(p2Mask, strel('disk',5));
        [p, ~] = phaseCompensation(p, 2, p2Mask);
        pNeg = p < 0;
        if any(pNeg(:))
            p = p - sum(p(pNeg)) / sum(pNeg(:));
        end
        retPhase(:,:,iter) = single(p);
    end

    % Save results
    fileName = strcat('Field_', sFile, '_rev2');
    save(fullfile(outDir_w, strcat(fileName, '.mat')), ...
        'retAmplitude', 'retPhase', 'f_dx_s', 'f_dy_s', 'NA', 'lambda', 'res', 'ZP');

    elapsed = toc(s_t0);
    sampleTimes(sampleNum) = elapsed;
    sampleLogs{sampleNum}  = sprintf('Sample %d/%d done in %.1f s -> %s', ...
        sampleNum, nSamples, elapsed, fileName);
end

% Flush per-sample log messages (serial, after parfor)
for sampleNum = 1:nSamples
    log_msg(sampleLogs{sampleNum});
end

log_msg(sprintf('=== Stage 1: Field Retrieval finished in %.1f s ===', toc(stage_t0)));
fclose(log_fid);
