function stats = readGe5Scans(cache)
% Stream the local GE5 variant. The padded header ends at byte 8192,
% even when EDF_HeaderSize reports the unpadded length (8130).
if ~isfolder(cache), mkdir(cache); end
files = dir(fullfile('ge5','*.edf.ge5'));
assert(~isempty(files),'No scans in ge5/. Run python restore_ge5.py first.');
stats = table;
for i = 1:numel(files)
    file = files(i);
    path = fullfile(cache,[file.name '.mat']);
    key = [file.bytes file.datenum];
    if exist(path,'file')
        saved = load(path,'key','info');
        if isequal(saved.key,key)
            stats = [stats; saved.info]; %#ok<AGROW>
            continue
        end
    end
    [avg,peak,info] = readStack(file);
    save(path,'avg','peak','info','key','-v6');
    stats = [stats; info]; %#ok<AGROW>
    fprintf('%s  mean %.2f  median frame maximum per pixel %.1f  bright %.0f-%.0f\n', ...
        file.name,mean(avg(:)),median(peak(:)),min(info.above2300),max(info.above2300));
end
writetable(stats,fullfile(cache,'frames.csv'));
end

function [avg,peak,info] = readStack(file)
fid = fopen(fullfile(file.folder,file.name),'r','ieee-le');
assert(fid>=0,'Cannot open %s',file.name);
guard = onCleanup(@() fclose(fid));
header = fread(fid,8192,'*char')';
token = regexp(header,'Num_Images\s*=\s*(\d+)','tokens','once');
n = str2double(token{1});
assert(contains(header,'LowByteFirst') && contains(header,'UnsignedShort') ...
    && n>0 && file.bytes==8192+2048^2*2*n,'Unexpected GE5 format in %s',file.name);
avg = zeros(2048,'single');
peak = zeros(2048,'uint16');
values = zeros(n,3);
for j=1:n
    frame = fread(fid,[2048 2048],'*uint16');
    assert(numel(frame)==2048^2,'Truncated frame in %s',file.name);
    avg = avg + single(frame);
    peak = max(peak,frame);
    values(j,:) = [mean(frame(:)),nnz(frame>2300),nnz(frame>=16349)];
end
avg = avg'/n;
peak = peak';
info = table(repmat(string(file.name),n,1),(1:n)',values(:,1),values(:,2),values(:,3), ...
    'VariableNames',{'file','frame','meanADU','above2300','atOrAbove16349'});
end
