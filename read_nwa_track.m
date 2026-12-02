function track = read_nwa_track(method,scale,id)
% Read one archived NWA track by its stable ID, e.g. read_nwa_track('SC',5,430).
% day is the 1-based snapshot index; geometry.mat contains time and xh/yh.
root = fileparts(mfilename('fullpath'));
method = validatestring(method,{'SC','STC'});
assert(ismember(scale,[0 1 3 5]) && isscalar(scale),'Unknown scale');
folder = fullfile(root,sprintf('%s_%ddeg',method,scale));
idx = load(fullfile(folder,'tracks_index.mat'));
validateattributes(id,{'numeric'},{'real','scalar','integer','>=',1,'<=',numel(idx.start_index)});
first = double(idx.start_index(id));
last = double(idx.end_index(id));
track.day = (first:last)';
track.xloc = cell(size(track.day));
track.yloc = cell(size(track.day));
if strcmp(method,'SC')
    for k = ceil(first/32):ceil(last/32)
        b = load(fullfile(folder,'snapshots',sprintf('block_%03d.mat',k)));
        for j = find(b.track_id(:)==id)'
            span = double(b.pixel_offset(j))+1:double(b.pixel_offset(j+1));
            [x,y] = ind2sub([775 845],double(b.pixel_index(span)));
            t = double(b.time_index(j))-first+1;
            track.xloc{t} = single(x(:));
            track.yloc{t} = single(y(:));
        end
    end
    track.ori_day = first;
    track.ori_order = double(idx.ori_order(id));
    split = idx.split_track_id==id;
    track.split_day = double(idx.split_time_index(split));
    track.split_num = double(idx.split_daughters(split));
    expected = double(idx.pixel_time_sum(id));
else
    % MATLAB v7 stores this connected-component structure as one variable.
    s = load(fullfile(folder,'connected_components.mat'),'bw');
    pixels = double(s.bw.PixelIdxList{id}(:)); shape = s.bw.ImageSize;
    clear s
    [x,y,t] = ind2sub(shape,pixels);
    if ~issorted(t)
        [t,order] = sort(t); x = x(order); y = y(order);
    end
    counts = accumarray(t-first+1,1,[numel(track.day) 1]);
    track.xloc = mat2cell(single(x),counts,1);
    track.yloc = mat2cell(single(y),counts,1);
    expected = double(idx.voxel_count(id));
end
counts = cellfun(@numel,track.xloc);
assert(numel(counts)==double(idx.n_steps(id)) && all(counts>0) && sum(counts)==expected);
end
