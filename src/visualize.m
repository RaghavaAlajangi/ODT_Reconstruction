% Stage 4: Visualization
% Requires: spath (set by main.sh)
if ~exist('spath','var'), error('spath not set. Launch via main.sh'); end

log_file = fullfile(spath, 'out.log');
log_fid  = fopen(log_file, 'a');
log_msg  = @(msg) fprintf(log_fid, '[%s] %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), msg);

log_msg('=== Stage 4: Visualization started ===');
stage_t0 = tic;

n_m = 1.337;
n_s = 1.37;

batchList = dir(fullfile(spath, 'batch*'));
for batchNum = 1:length(batchList)
    frDir      = fullfile(spath, batchList(batchNum).name, 'field_retrieval');
    sampleList = dir(fullfile(frDir, 'Tomogram_Field_sample*_Tomog.mat_rev2.mat.mat'));
    figure,
    for sampleNum = 1:length(sampleList)
        load(fullfile(frDir, sampleList(sampleNum).name));
        subplot(3,4,sampleNum)
        imagesc(max(Reconimg,[],3), [1.337 1.37]), axis image, colormap('jet'), axis off
    end
end

batchList = dir(fullfile(spath, 'batch*'));
for batchNum = 1:length(batchList)
    frDir      = fullfile(spath, batchList(batchNum).name, 'field_retrieval');
    sampleList = dir(fullfile(frDir, 'Tomogram_Field_sample*_Tomog.mat_rev2.mat.mat'));
    for sampleNum = 1:length(sampleList)
        load(fullfile(frDir, sampleList(sampleNum).name));
        ZP4 = round(size(Reconimg,1));
        ZP5 = round(size(Reconimg,3));
        figure,
        subplot(221), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(end/2+0,:,:))))', [1.337-0.005 n_s]), axis image, colorbar
        subplot(222), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(:,end/2+0,:))))', [1.337-0.005 n_s]), axis image, colorbar
        subplot(223), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3,  real(squeeze(Reconimg(:,:,end/2+1))),   [1.337-0.005 n_s]), axis image, colorbar
        subplot(224), imagesc(max(real(Reconimg),[],3), [1.337-0.005 n_s]), axis image, axis off
        colormap('jet')
    end
end

batchList = dir(fullfile(spath, 'batch*'));
batchNum  = 2;
frDir     = fullfile(spath, batchList(batchNum).name, 'field_retrieval');
sampleList = dir(fullfile(frDir, 'Tomogram_Field_sample*_Tomog.mat_rev2.mat.mat'));

sampleNum = 6;
load(fullfile(frDir, sampleList(sampleNum).name));
ZP4 = round(size(Reconimg,1)); ZP5 = round(size(Reconimg,3));
figure,
subplot(221), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(end/2-19,:,:))))', [1.337-0.005 n_s]), axis image, colorbar
subplot(222), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(:,end/2-5,:))))',  [1.337-0.005 n_s]), axis image, colorbar
subplot(223), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3,  real(squeeze(Reconimg(:,:,end/2+3))),   [1.337-0.005 n_s]), axis image, colorbar
subplot(224), imagesc(max(real(Reconimg),[],3), [1.337-0.005 n_s]), axis image, axis off
colormap('jet')

sampleNum = 8;
load(fullfile(frDir, sampleList(sampleNum).name));
ZP4 = round(size(Reconimg,1)); ZP5 = round(size(Reconimg,3));
figure,
subplot(221), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(end/2-20,:,:))))', [1.337-0.005 n_s]), axis image, colorbar
subplot(222), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(:,end/2-4,:))))',  [1.337-0.005 n_s]), axis image, colorbar
subplot(223), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3,  real(squeeze(Reconimg(:,:,end/2+3))),   [1.337-0.005 n_s]), axis image, colorbar
subplot(224), imagesc(max(real(Reconimg),[],3), [1.337-0.005 n_s]), axis image, axis off
colormap('jet')

sampleNum = 10;
load(fullfile(frDir, sampleList(sampleNum).name));
ZP4 = round(size(Reconimg,1)); ZP5 = round(size(Reconimg,3));
figure,
subplot(221), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(end/2-23,:,:))))', [1.337-0.005 n_s]), axis image, colorbar
subplot(222), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(:,end/2-4,:))))',  [1.337-0.005 n_s]), axis image, colorbar
subplot(223), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3,  real(squeeze(Reconimg(:,:,end/2+8))),   [1.337-0.005 n_s]), axis image, colorbar
subplot(224), imagesc(max(real(Reconimg),[],3), [1.337-0.005 n_s]), axis image, axis off
colormap('jet')

sampleNum = 11;
load(fullfile(frDir, sampleList(sampleNum).name));
ZP4 = round(size(Reconimg,1)); ZP5 = round(size(Reconimg,3));
figure,
subplot(221), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(end/2-3,:,:))))', [1.337-0.005 n_s]), axis image, colorbar
subplot(222), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP5)-ZP5/2)*res4, (real(squeeze(Reconimg(:,end/2-4,:))))', [1.337-0.005 n_s]), axis image, colorbar
subplot(223), imagesc(((1:ZP4)-ZP4/2)*res3, ((1:ZP4)-ZP4/2)*res3,  real(squeeze(Reconimg(:,:,end/2+7))),  [1.337-0.005 n_s]), axis image, colorbar
subplot(224), imagesc(max(real(Reconimg),[],3), [1.337-0.005 n_s]), axis image, axis off
colormap('jet')

log_msg(sprintf('=== Stage 4: Visualization finished in %.1f s ===', toc(stage_t0)));
fclose(log_fid);
