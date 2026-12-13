function runProfiles(distance_mm,energy_keV,output)
% Default distance comes from room-temperature BCC in scan 94.
% Supply a positive distance in mm to override the fit.
arguments
    distance_mm double = []
    energy_keV (1,1) double {mustBePositive} = 71.676
    output (1,1) string = "results"
end
pitch = 0.200;
fitDistance = isempty(distance_mm);
if fitDistance, distance_mm = 1000; end
validateattributes(distance_mm,{'double'},{'scalar','positive','finite'});
seed = [1030 993.7]; % one-based column, row from the preview
fitScans = [103 108 113 118 123];
cache = 'cache';
if ~isfolder(output), mkdir(output); end
stats = readGe5Scans(cache);
names = unique(stats.file);
ids = str2double(extractBetween(names,'dark_after_','.edf.ge5'));
assert(isequal(ids,(93:126)'),'Expected scans 93 through 126.');
get = @(i) load(fullfile(cache,names(i)+".mat"),'avg','peak','info');
d = get(1);
assert(height(d.info)==10 && height(stats)==1330);
% The first frame has a distinct readout pedestal. Use its weight in the
% target acquisition, and estimate the other frames from dark frames 2:10.
fid = fopen(fullfile('ge5',names(1)),'r','ieee-le');
fseek(fid,8192,'bof');
first = fread(fid,[2048 2048],'uint16=>single')';
fclose(fid);
dark40 = (first + 39*(10*d.avg-first)/9)/40;
[x,y] = meshgrid(1:2048);
mask = detectorMask(x,y,d.avg);
points = table;
for i=2:numel(ids)
    scanData = get(i);
    assert(height(scanData.info)==40);
    net = double(scanData.avg)-double(dark40);
    net(~mask) = NaN;
    p = inspectRings(net,seed);
    p.scan = repmat(ids(i),height(p),1);
    p.fitScan = ismember(p.scan,fitScans);
    points = [points;p]; %#ok<AGROW>
    fprintf('Scan %d: %d sector peaks\n',ids(i),height(p));
end
% Refit the orientation at the new distance until the corrected ring
% positions and distance agree. Each scan-94 BCC radius gets one vote.
for it=1:5
    [g,centerOnly,points,quality] = fitRings(points,distance_mm/pitch,seed);
    reference = referenceRings(quality(ismember(quality.scan,[94 96]),:),energy_keV,pitch);
    reference = reference(reference.phase=="BCC",:);
    reference.usedForDistance = reference.scan==94 & fitDistance;
    if ~fitDistance, break; end
    rt = reference(reference.usedForDistance,:);
    assert(isequal(rt.band,[3 5 7 10 11 13]'),'Review scan 94 BCC assignments.');
    fitted = rt.pxPerMm\rt.radius_px;
    if abs(fitted-distance_mm)<1e-7, break; end
    assert(it<5,'Distance fit did not converge.');
    distance_mm = fitted;
end
L = distance_mm/pitch;
reference.impliedDistance_mm = reference.radius_px./reference.pxPerMm;
reference.expectedRadius_px = distance_mm*reference.pxPerMm;
reference.errorAt1000mm_px = reference.radius_px-1000*reference.pxPerMm;
reference.positionError_px = reference.radius_px-reference.expectedRadius_px;
writetable(reference,fullfile(output,'distance_reference.csv'));
writetable(quality,fullfile(output,'rings.csv'));
writetable(points,fullfile(output,'sector_peaks.csv'));
writetable(stats,fullfile(output,'frames.csv'));
shift = (g(1:2)-1024.5)*pitch;
geometry = table(distance_mm,energy_keV,pitch,g(1),g(2),shift(1),shift(2), ...
    g(3),g(4),asind(g(3)),asind(g(4)),asind(norm(g(3:4))), ...
    'VariableNames',{'distance_mm','energy_keV','pitch_mm','column_px','row_px', ...
    'beam_right_mm','beam_down_mm','dz_dcolumn','dz_drow', ...
    'column_inclination_deg','row_inclination_deg','tilt_deg'});
disp(geometry);
writetable(geometry,fullfile(output,'geometry.csv'));
for train=[true false]
    p = points(points.fitScan==train,:);
    fprintf('fitScan=%d: %d peaks, RMS %.4f -> %.4f -> %.4f px\n',train, ...
        height(p),sqrt(mean(p{:,{'midpoint_error_px','centerOnly_error_px','corrected_error_px'}}.^2)));
end
radius = ringRadius(x,y,g,L);
save(fullfile(output,'calibration.mat'),'g','centerOnly','geometry','fitScans', ...
    'mask','dark40','radius','reference','-v7.3');
for scan=[103 126]
    img = centeredScan(scan,output);
    preview = min(1,asinh(max(0,img-5)/15)/asinh(600/15));
    preview(~isfinite(img)) = 0;
    imwrite(preview,fullfile(output,sprintf('centered_%06d.png',scan)));
end
writeProfiles(output,names,ids,get,mask,radius,dark40,geometry,points,quality);
plotDistanceReference(output);
end

function mask = detectorMask(x,y,dark)
% This detector view only. Exclude the stop and its two leads, the outer
% border, obvious dark outliers and the lower half of column 950.
mask = x>8 & y>8 & x<=2040 & y<=2040 & dark>1600 & dark<2200;
mask(1025:end,950) = false;
mask = mask & hypot(x-1030,y-994)>=228;
leadX = [1 60 112 230 323 440 540 685 750 850 1005];
leadY = [1770 1682 1640 1575 1530 1490 1457 1351 1296 1180 1024];
lineY = interp1(leadX,leadY,1:2048);
mask = mask & (isnan(lineY) | abs(y-lineY)>25);
end
