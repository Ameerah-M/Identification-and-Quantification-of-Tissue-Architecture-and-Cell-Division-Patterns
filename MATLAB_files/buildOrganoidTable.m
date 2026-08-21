function organoidTable = buildOrganoidTable(organoidMaskDir)
% BUILDORGANOIDTABLE  Build the Organoid table from Cellpose actin mask files.
%
%   All files in organoidMaskDir are treated as organoid masks regardless
%   of filename — no channel number assumptions are made.
%
%   Input:
%       organoidMaskDir  - folder containing Cellpose organoid *_masks.npy files
%
%   Output:
%       organoidTable - MATLAB table with one row per segmented organoid, columns:
%           OrganoidID    (string)  - unique ID: '<ImageID>_org<NNN>'
%           ImageID       (string)  - acquisition identifier (channel-stripped)
%           LocalLabel    (uint16)  - raw Cellpose label within this image
%           Area          (double)  - organoid area in pixels
%           Centroid_X    (double)
%           Centroid_Y    (double)
%           BBox_X        (double)
%           BBox_Y        (double)
%           BBox_W        (double)
%           BBox_H        (double)
%           Perimeter     (double)
%           Eccentricity  (double)
%           Solidity      (double)
%
%   Dependencies: readNPY.m  (github.com/kwikteam/npy-matlab)
%                 parseImageID.m

files = dir(fullfile(organoidMaskDir, '*_masks.npy'));
if isempty(files)
    error('No _masks.npy files found in organoid folder: %s', organoidMaskDir);
end

allRows = {};

for f = 1:numel(files)
    fname   = files(f).name;
    fpath   = fullfile(organoidMaskDir, fname);
    imageID = parseImageID(fname);

    fprintf('Processing organoids: %s\n', fname);

    % Load mask array (H x W, labels 1..N, 0 = background).
    % Force to double so regionprops treats it as a LABEL MATRIX, not a
    % binary image. readNPY can return uint16/int32/single depending on how
    % the .npy was written; a logical or single mask makes regionprops
    % collapse all objects or return inconsistent (empty) property values,
    % which is the root cause of the downstream cell2mat failure.
    mask  = double(readNPY(fpath));

    % Skip empty masks — a mask with no labelled objects (max == 0) produces
    % zero regionprops entries. This happens when border-cleanup removed all
    % organoids that were touching the image edge. Nothing to add for this file.
    if max(mask(:)) == 0
        fprintf('  [SKIP] %s contains no organoids (empty mask) — skipped.\n', fname);
        continue;
    end

    props = regionprops(mask, 'Area', 'Centroid', 'BoundingBox', ...
                               'Perimeter', 'Eccentricity', 'Solidity');

    nOrganoids = numel(props);
    for o = 1:nOrganoids
        % Defensive check: regionprops returns an entry for every label
        % number up to max(mask(:)), even if that label has zero pixels
        % (e.g. removed during border-cleanup preprocessing without
        % renumbering). Such "gapped" labels have EMPTY properties and
        % would corrupt the table if not skipped here. Check ALL properties
        % used below, since a partially-empty entry is what breaks cell2mat.
        if isempty(props(o).Area)         || isempty(props(o).Centroid)     || ...
           isempty(props(o).BoundingBox)  || isempty(props(o).Perimeter)    || ...
           isempty(props(o).Eccentricity) || isempty(props(o).Solidity)
            fprintf('  [SKIP] Label %d has no/partial pixels (gap in numbering) — skipped.\n', o);
            continue;
        end

        localLabel = uint16(o);
        organoidID = sprintf('%s_org%04d', char(imageID), localLabel);
        bbox       = props(o).BoundingBox;

        row = {organoidID, imageID, localLabel, ...
               props(o).Area, ...
               props(o).Centroid(1), props(o).Centroid(2), ...
               bbox(1), bbox(2), bbox(3), bbox(4), ...
               props(o).Perimeter, ...
               props(o).Eccentricity, ...
               props(o).Solidity};

        allRows(end+1, :) = row; %#ok<AGROW>
    end
end

varNames = {'OrganoidID', 'ImageID', 'LocalLabel', ...
            'Area', 'Centroid_X', 'Centroid_Y', ...
            'BBox_X', 'BBox_Y', 'BBox_W', 'BBox_H', ...
            'Perimeter', 'Eccentricity', 'Solidity'};

if isempty(allRows)
    error(['No organoids found across any mask file. All masks may be ' ...
           'empty after border-cleanup. Check preprocessMasks.m / removeBorders.m.']);
end

organoidTable = cell2table(allRows, 'VariableNames', varNames);
organoidTable.OrganoidID  = string(organoidTable.OrganoidID);
organoidTable.ImageID     = string(organoidTable.ImageID);

% Ensure LocalLabel is a uint16 numeric column. cell2table may leave this
% as either a cell column (if any entry was non-scalar) or an already-numeric
% column (if all entries were uniform scalars) — handle both cases robustly.
if iscell(organoidTable.LocalLabel)
    organoidTable.LocalLabel = uint16(cell2mat(organoidTable.LocalLabel));
else
    organoidTable.LocalLabel = uint16(organoidTable.LocalLabel);
end

fprintf('Organoid table complete: %d rows across %d images.\n', ...
        height(organoidTable), numel(files));
end
