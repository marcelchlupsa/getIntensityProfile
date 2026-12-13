function writeProfiles(output,names,ids,get,mask,radius,dark40,geometry,points,quality)
% Bin measured pixel centers directly. Do not resample the measured data.
folder = fullfile(output,'profiles');
if ~isfolder(folder), mkdir(folder); end
bin = 1+round(radius(mask));
n = max(bin);
integrate = @(a) accumarray(bin,double(a(mask)),[n 1],@sum);
count = accumarray(bin,1,[n 1]);
r = (0:n-1)';
mm = r*geometry.pitch_mm;
twoTheta = atand(mm/geometry.distance_mm);
lambda_A = 12.398419843320026/geometry.energy_keV;
q = 4*pi*sind(twoTheta/2)/lambda_A;
darkSum = integrate(dark40);
profiles = NaN(n,numel(ids));
summary = table(ids,names,'VariableNames',{'scan','file'});
summary.frames = zeros(height(summary),1);
summary.pixelsAtCeiling = zeros(height(summary),1);
summary.sectorPeaks = zeros(height(summary),1);
summary.centerOnlyRMS_px = NaN(height(summary),1);
summary.correctedRMS_px = NaN(height(summary),1);
for i=1:numel(ids)
    data = get(i);
    frames = height(data.info);
    rawSum = integrate(data.avg);
    net = rawSum-darkSum;
    if i==1, net(:) = NaN; end % the reference itself has no corrected profile
    clipped = integrate(data.peak>=16349);
    profile = table(r,mm,twoTheta,q,count,rawSum./count,net./count,net, ...
        frames*net,clipped,'VariableNames',{'radius_px','radius_mm','twoTheta_nominal_deg', ...
        'q_nominal_invA','pixels','raw_mean_ADU','net_mean_ADU','net_sum_ADU_per_frame', ...
        'net_sum_ADU_all_frames','pixelsAtCeiling'});
    profile{count==0,6:9} = NaN;
    writetable(profile,fullfile(folder,names(i)+".csv"));
    profiles(:,i) = profile.net_mean_ADU;
    summary.frames(i) = frames;
    summary.pixelsAtCeiling(i) = sum(clipped);
    p = points(points.scan==ids(i),:);
    summary.sectorPeaks(i) = height(p);
    summary.centerOnlyRMS_px(i) = sqrt(mean(p.centerOnly_error_px.^2));
    summary.correctedRMS_px(i) = sqrt(mean(p.corrected_error_px.^2));
end
writetable(summary,fullfile(output,'scans.csv'));
allProfiles = array2table(profiles(:,2:end),'VariableNames',cellstr(compose('scan_%06d',ids(2:end))));
writetable([profile(:,1:5) allProfiles],fullfile(output,'net_profiles.csv'));
phaseCheck(output,quality,summary,profiles,geometry);
plotProfiles(output,summary,profiles,geometry,points,quality);
end
