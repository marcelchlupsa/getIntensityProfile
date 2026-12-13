function exportProfilesNpz(output)
% Export the existing corrected profile CSVs to NumPy archives.
arguments
    output (1,1) string = "results"
end
folder = fullfile(output,"profiles");
dest = fullfile(folder,"python_outputs");
if ~isfolder(dest), mkdir(dest); end
files = dir(fullfile(folder,"*.edf.ge5.csv"));
assert(~isempty(files),'No GE5 profile CSVs found in %s.',folder);
written = 0;
for file = files'
    profile = readtable(fullfile(folder,file.name));
    % The dark reference has no defined corrected intensities.
    if all(isnan(profile.net_mean_ADU)), continue; end
    [~,stem] = fileparts(file.name);
    writeArchive(fullfile(dest,string(stem)+".npz"),profile);
    written = written+1;
end
fprintf('Exported %d corrected profiles to %s.\n',written,dest);
end

function writeArchive(path,profile)
% NPZ is a ZIP archive with one NPY file per named array.
[~,~,endian] = computer;
stream = java.util.zip.ZipOutputStream(java.io.FileOutputStream(char(path)));
guard = onCleanup(@() stream.close());
for column = string(profile.Properties.VariableNames)
    values = profile.(column);
    if ismember(column,["pixels","pixelsAtCeiling"])
        assert(all(values>=0 & values==fix(values)));
        values = int64(values);
        dtype = '<i8';
    else
        values = double(values);
        dtype = '<f8';
    end
    % NPY 1.0 header with a 1-D shape, padded to a 64-byte boundary.
    header = sprintf('{''descr'': ''%s'', ''fortran_order'': False, ''shape'': (%d,), }', ...
        dtype,numel(values));
    padding = mod(-10-numel(header)-1,64);
    header = [uint8(header) repmat(uint8(32),1,padding) uint8(10)];
    assert(numel(header)<256);
    prefix = uint8([147 double('NUMPY') 1 0 numel(header) 0]);
    if endian=='B', values = swapbytes(values); end
    stream.putNextEntry(java.util.zip.ZipEntry(char(column+".npy")));
    stream.write(typecast([prefix header],'int8'));
    stream.write(typecast(values(:),'int8'));
    stream.closeEntry();
end
end
