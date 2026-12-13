function path = detectorSumGif(output)
% Make a looping 2 fps view of the 32 diffraction scans in filename order.
arguments
    output (1,1) string = "results"
end
scans = readtable(fullfile(output,'scans.csv'));
scans = sortrows(scans(~ismember(scans.scan,[93 95]),:),'scan');
assert(isequal(scans.scan,[94 96:126]') && all(scans.frames==40));
path = fullfile(output,'centered_detector_sums.gif');
map = gray(256);
delay = 0.5;
frames = zeros(1024,1024,height(scans),'uint8');
enhanced = frames;
for i = 1:height(scans)
    % Centering is linear, so the frame count restores the omega sum.
    scan = scans.scan(i);
    img = scans.frames(i)*centeredScan(scan,output);
    img(~isfinite(img)) = 0;
    img = imresize(img,0.5,'box');
    % Common asinh display stretch in summed ADU for all scans.
    frame = uint8(255*asinh(max(img,0)/160)/asinh(24000/160));
    % Keep the annotation inside the masked beamstop.
    frames(:,:,i) = labelScan(frame,scan);
    % Separate viewing copy. Set black and white levels independently per scan.
    limits = prctile(img(img>0),[15 99.9]);
    scaled = max(0,img-limits(1))/(limits(2)-limits(1));
    enhanced(:,:,i) = labelScan(uint8(255*asinh(15*scaled)/asinh(15)),scan);
end
saveLoop(path,frames,map,delay);
saveLoop(fullfile(output,'centered_detector_sums_autocontrast.gif'),enhanced,map,delay);
end

function grayFrame = labelScan(frame,scan)
labeled = insertText(frame,[513 513],sprintf('Scan %03d',scan), ...
    'AnchorPoint','Center','FontSize',27,'TextColor','white','BoxOpacity',0);
grayFrame = labeled(:,:,1);
end

function saveLoop(path,frames,map,delay)
stack = reshape(frames,1024,1024,1,[]);
imwrite(stack,map,path,'gif','LoopCount',Inf,'DelayTime',delay);
% GIF metadata expresses the frame delay in hundredths of a second.
info = imfinfo(path);
assert(numel(info)==size(frames,3) && all([info.DelayTime]==100*delay));
[decoded,palette] = imread(path,'gif','Frames','all');
assert(isequal(uint8(255*palette),uint8(255*map)));
assert(isequal(decoded,stack),'GIF frames differ from the source sequence.');
fprintf('Verified %d frames, %.1f s per frame, %.1f s per loop.\n', ...
    numel(info),delay,numel(info)*delay);
end
