function preprocessMasks(rawMaskDir, cleanedMaskDir)
% PREPROCESSMASKS  Apply removeBorders to all mask files in a folder.
%
%   Loads each *_masks.npy file, removes any labelled objects that touch
%   the image border, relabels remaining objects sequentially from 1,
%   and saves the result to cleanedMaskDir.
%
%   Paths are passed in from buildTables_main — no path editing here.
%
%   Inputs:
%       rawMaskDir     - folder containing raw *_masks.npy files
%       cleanedMaskDir - folder to write cleaned *_masks.npy files
%
%   Dependencies: readNPY.m, removeBorders.m

if ~isfolder(cleanedMaskDir)
    mkdir(cleanedMaskDir);
end

files = dir(fullfile(rawMaskDir, '*_masks.npy'));
if isempty(files)
    error('No *_masks.npy files found in: %s', rawMaskDir);
end

for f = 1:numel(files)
    fname = files(f).name;
    fpath = fullfile(rawMaskDir, fname);

    opath = fullfile(cleanedMaskDir, fname);

    mask        = readNPY(fpath);
    nBefore     = numel(unique(mask)) - 1;
    maskCleaned = removeBorders(mask);
    nAfter      = numel(unique(maskCleaned)) - 1;

    saveNPY(maskCleaned, opath);

    fprintf('  %-55s  %d -> %d objects (%d removed)\n', ...
            fname, nBefore, nAfter, nBefore - nAfter);
end

fprintf('  Done: %d files processed.\n', numel(files));
end


function saveNPY(data, filepath)
% SAVENPY  Save a uint16 2D array as a .npy file (NPY v1.0 format).
    data = uint16(data);
    [rows, cols] = size(data);

    magic   = uint8([147, 78, 85, 77, 80, 89]);
    major   = uint8(1);
    minor   = uint8(0);
    descStr = sprintf( ...
        '{''descr'': ''<u2'', ''fortran_order'': False, ''shape'': (%d, %d), }', ...
        rows, cols);

    headerLen = 10 + 2 + length(descStr) + 1;
    padNeeded = mod(64 - mod(headerLen, 64), 64);
    descStr   = [descStr repmat(' ', 1, padNeeded) newline];

    fid = fopen(filepath, 'wb');
    if fid == -1, error('Cannot write to: %s', filepath); end
    fwrite(fid, magic,            'uint8');
    fwrite(fid, major,            'uint8');
    fwrite(fid, minor,            'uint8');
    fwrite(fid, uint16(length(descStr)), 'uint16', 0, 'ieee-le');
    fwrite(fid, uint8(descStr),   'uint8');
    fwrite(fid, data',            'uint16', 0, 'ieee-le');
    fclose(fid);
end
