% Stage 3a: Tile Stitching (full-volume tomograms, v1)
% Requires: spath, stitch_batch (set by main.sh)
if ~exist('spath','var'),       error('spath not set. Launch via main.sh'); end
if ~exist('stitch_batch','var'), error('stitch_batch not set. Launch via main.sh'); end

log_file = fullfile(spath, 'out.log');
log_fid  = fopen(log_file, 'a');
log_msg  = @(msg) fprintf(log_fid, '[%s] %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'), msg);

log_msg('=== Stage 3a: Tile Stitching (v1) started ===');
stage_t0 = tic;

cd(fullfile(spath, stitch_batch, 'field_retrieval'))

n_m=1.337;
n_s=1.372;

tomoList2=dir(strcat('Tomogram_Field_sample',sprintf('%03d',1),'_meshScan*.mat_rev2.mat.mat'));
log_msg(sprintf('Found %d tomogram tiles', length(tomoList2)));
load(tomoList2(1).name);

tile_rows=sqrt(length(tomoList2));
tile_cols=sqrt(length(tomoList2));
tiles = cell(tile_rows, tile_cols);
idx = 1;
log_msg(sprintf('Loading %dx%d tile grid', tile_rows, tile_cols));
load_t0 = tic;
for r = 1:tile_rows
    for c = 1:tile_cols
        if mod(r,2)==1 % left-to-right
            col = tile_cols - c + 1;
        else % right-to-left (bidirectional scan)
            col = c;
        end
        load(tomoList2(idx).name);
        tiles{r,col} =max(Reconimg(:,:,end/2-end/4:end/2+end/4),[],3);
        idx = idx + 1;
    end
end
log_msg(sprintf('Tile loading done in %.1f s', toc(load_t0)));

tile_size=size(Reconimg);
stitched = zeros(tile_rows * tile_size(1), tile_cols * tile_size(2));
positions = zeros(tile_rows, tile_cols, 2);

stitched(1:tile_size(1), 1:tile_size(2)) = tiles{1,1};
positions(1,1,:) = [1, 1];

for r = 1:tile_rows
    for c = 1:tile_cols
        if r == 1 && c == 1
            continue
        end
        if c > 1
            ref = (tiles{r, c-1});
            curr = (tiles{r, c});
            corrVal = xcorr2(gradient(ref), gradient(curr));
            corrVal(end/2-tile_size(1)/2:end/2+tile_size(1)/2,end/2-tile_size(2)/2:end/2+tile_size(2)/2)=0;
            [~, imax] = max(abs(corrVal(:)));
            [ypeak, xpeak] = ind2sub(size(corrVal), imax);
            corr_offset = [ypeak - size(ref,1), xpeak - size(ref,2)];
            offset = corr_offset;
            ref_pos = squeeze(positions(r, c-1, :))';
            new_pos = ref_pos + offset;
        else
            ref = tiles{r-1, c};
            curr = tiles{r, c};
            corrVal = xcorr2(gradient(ref), gradient(curr));
            corrVal(end/2-tile_size(1)/2:end/2+tile_size(1)/2,end/2-tile_size(2)/2:end/2+tile_size(2)/2)=0;
            [maxVal, imax] = max(abs(corrVal(:)));
            [ypeak, xpeak] = ind2sub(size(corrVal), imax);
            corr_offset = [ypeak - size(ref,1), xpeak - size(ref,2)];
            offset = corr_offset;
            ref_pos = squeeze(positions(r-1, c, :))';
            new_pos = ref_pos + offset;
        end
        positions(r, c, :) = new_pos;
    end
end

min_y = min(positions(:,:,1), [], 'all');
min_x = min(positions(:,:,2), [], 'all');
positions(:,:,1) = positions(:,:,1) - min_y + 1;
positions(:,:,2) = positions(:,:,2) - min_x + 1;
max_y = max(positions(:,:,1), [], 'all') + tile_size(1);
max_x = max(positions(:,:,2), [], 'all') + tile_size(2);
stitched = zeros(max_y, max_x, 'like', tiles{1,1});

for r = 1:tile_rows
    for c = 1:tile_cols
        y = round(positions(r,c,1));
        x = round(positions(r,c,2));
        tile = tiles{r,c};
        stitched(y:y+tile_size(1)-1, x:x+tile_size(2)-1) = tile;
    end
end

ZP4=round(size(stitched,1));
ZP5=round(size(stitched,3));
figure,imagesc(((1:ZP4)-ZP4/2)*res3,((1:ZP4)-ZP4/2)*res3,conv2(stitched,fspecial('disk',1),'same'),[n_m n_s]),axis image
xlabel('\mum');
ylabel('\mum');

log_msg('Saving stitched_Tomogram.mat');
save('stitched_Tomogram.mat','stitched','res3','res4');
log_msg(sprintf('=== Stage 3a: Tile Stitching (v1) finished in %.1f s ===', toc(stage_t0)));
fclose(log_fid);

stitched(find(stitched==0))=n_m;

[H, W, ~] = size(stitched);

fig = figure('Color','black');
ax = axes('Parent', fig);
imagesc(((1:ZP4)-ZP4/2)*res3,((1:ZP4)-ZP4/2)*res3,conv2(stitched,fspecial('disk',1),'same'), 'Parent', ax);

axis(ax, 'image');
colormap('bone');
ax.CLim=[1.342 1.362];
xlabel('x (\mum)');
ylabel('y (\mum)');
c=colorbar;
c.Color='w';
c.Position=[0.902365185674867,0.115084247291850,0.035030103995621,0.804580547588513];
ax.XColor='w';
ax.YColor='w';

set(gcf,'Position',[680,580,609,518]);
