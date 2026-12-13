function testProfiles(output)
arguments
    output (1,1) string = "results"
end
% Independent synthetic ray-plane intersection, including both tilt axes.
L = 5000;
ax = 0.011; ay = -0.007;
R = [1 0 0;0 cos(ax) -sin(ax);0 sin(ax) cos(ax)]* ...
    [cos(ay) 0 sin(ay);0 1 0;-sin(ay) 0 cos(ay)];
truth = [1029.3 993.8 R(3,1:2)];
[az,band] = ndgrid(0:5:355,1:5);
band = band(:);
az = az(:);
r = 200+180*band;
ray = [r.*cosd(az) r.*sind(az) L*ones(size(r))];
hit = ray.*(L*R(3,3)./(ray*R(:,3)));
d = (hit-[0 0 L])*R;
x = d(:,1)+truth(1); y = d(:,2)+truth(2);
assert(max(abs(ringRadius(x,y,truth,L)-r))<1e-8);
p = table(band,az,x,y,ones(size(r)),true(size(r)), ...
    'VariableNames',{'band','azimuth_deg','column_px','row_px','scan','fitScan'});
g = fitRings(p,L,[1030 994]);
assert(norm(g-truth)<1e-7);
disp('Synthetic detector geometry recovered.');

c = load(fullfile(output,'calibration.mat'));
geometry = readtable(fullfile(output,'geometry.csv'));
assert(geometry.energy_keV==c.geometry.energy_keV);
assert(abs(geometry.distance_mm-c.geometry.distance_mm)<1e-8);
ref = c.reference;
if any(ref.usedForDistance)
    assert(isequal(ref.usedForDistance,ref.scan==94) && all(ref.phase=="BCC"));
    % Independent check using the reciprocal lattice and Bragg's law.
    expectedQ = 2*pi*sqrt([2 4 6 8 10 14]')/2.947;
    predicted = geometry.distance_mm/geometry.pitch_mm* ...
        tan(2*asin(expectedQ*12.398419843320026/(4*pi*geometry.energy_keV)));
    for scan=[94 96]
        b = ref(ref.scan==scan,:);
        assert(max(abs(predicted-b.expectedRadius_px))<1e-7);
        err = sqrt(mean((b.radius_px-predicted).^2));
        fprintf('Scan %d BCC position RMS %.3f -> %.3f px\n',scan, ...
            sqrt(mean(b.errorAt1000mm_px.^2)),err);
        assert(err<0.5 && max(abs(b.positionError_px))<1);
    end
end
combined = readtable(fullfile(output,'net_profiles.csv'));
theta = atan(combined.radius_mm/geometry.distance_mm)/2;
expectedQ = 4*pi*geometry.energy_keV*sin(theta)/12.398419843320026;
assert(max(abs(combined.q_nominal_invA-expectedQ))<1e-10);
s = readtable(fullfile(output,'scans.csv'),'TextType','string');
assert(height(s)==34 && sum(s.frames)==1330);
assert(nnz(s.sectorPeaks)==32 && s.sectorPeaks(s.scan==95)==0);
assert(all(s.correctedRMS_px(s.sectorPeaks>0)<s.centerOnlyRMS_px(s.sectorPeaks>0)));
for i=1:height(s)
    path = fullfile(output,'profiles',s.file(i));
    a = readtable(path+".csv");
    assert(isfile(path+".png") && ~isempty(imfinfo(path+".png")));
    assert(sum(a.pixels)==nnz(c.mask) && sum(a.pixelsAtCeiling)==s.pixelsAtCeiling(i));
    assert(all(diff(a.radius_px)==1) && all(diff(a.q_nominal_invA)>0));
    assert(isequal(a.q_nominal_invA,combined.q_nominal_invA));
    if i==1
        assert(all(isnan(a.net_mean_ADU)));
    else
        ok = a.pixels>0;
        err = a.net_mean_ADU(ok).*a.pixels(ok)*s.frames(i)-a.net_sum_ADU_all_frames(ok);
        assert(max(abs(err))<1e-5 && all(isnan(a.net_mean_ADU(~ok))));
    end
end
% Re-read a full scan independently. Verify frame order, orientation, dark
% subtraction and radial sums for all measured bins directly from raw counts.
file = 'dark_after_000103.edf.ge5';
fid = fopen(fullfile('ge5',file),'r','ieee-le');
fseek(fid,8192,'bof');
bins = 1+round(c.radius(c.mask));
total = zeros(max(bins),1);
for k=1:40
    frame = fread(fid,[2048 2048],'uint16')';
    total = total+accumarray(bins,frame(c.mask));
end
assert(isempty(fread(fid,1,'uint8')));
fclose(fid);
a = readtable(fullfile(output,'profiles',[file '.csv']));
err = (total./40-accumarray(bins,double(c.dark40(c.mask))))./a.pixels-a.net_mean_ADU;
assert(max(abs(err),[],'omitnan')<0.00025);
fprintf('Verified all 34 profiles. Maximum scan 103 mean error %.6f ADU.\n',max(abs(err)));
t = readtable(fullfile(output,'distance_check.csv'),'TextType','string');
for phase=["BCC","FCC"]
    q = t(t.phase==phase,:);
    fprintf('%s: median distance %.2f mm, maximum model RMS %.3f px\n',phase, ...
        median(q.distanceCheck_mm),max(q.rms_px));
end
end
