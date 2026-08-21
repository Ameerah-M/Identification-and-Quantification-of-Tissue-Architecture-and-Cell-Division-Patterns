function nucleiTable = buildNucleiTable(nucleiMaskDir, organoidMaskDir)
% BUILDNUCLEITABLE  Build the Nuclei table from Cellpose DAPI mask files.
%
%   Each nucleus (= one cell) is spatially matched to the organoid region
%   it sits within, using the Cellpose organoid mask files. OrganoidID is
%   the foreign key linking this table to organoidTable.
%
%   Both nuclei and organoid masks come from Cellpose and are read as
%   _masks.npy files. There is no separate cells table — the nucleus IS
%   the cell.
%
%   Inputs:
%       nucleiMaskDir   - folder containing Cellpose DAPI *_masks.npy files
%       organoidMaskDir - folder containing Cellpose organoid *_masks.npy files
%
%   Output:
%       nucleiTable - MATLAB table with one row per nucleus/cell, columns:
%           NucleusID        (string)  - unique ID: '<ImageID>_nuc<NNN>'
%           OrganoidID       (string)  - FK -> organoidTable (<missing> if unmatched)
%           ImageID          (string)  - acquisition identifier (channel-stripped)
%           NucleusNumber    (uint16)  - raw Cellpose label within this image
%           Area             (double)  - nucleus area in pixels
%           Centroid_X       (double)
%           Centroid_Y       (double)
%           BBox_X           (double)
%           BBox_Y           (double)
%           BBox_W           (double)
%           BBox_H           (double)
%           Perimeter        (double)
%           Eccentricity     (double)
%           Solidity         (double)
%           OrganoidMatched  (logical) - false if nucleus falls outside any organoid
%           DistToOrgCentre_Norm (double) - distance from nucleus centroid to its
%                              organoid's centroid, normalised by the organoid's
%                              equivalent diameter (=2*sqrt(Area/pi)). NaN if
%                              unmatched. 0 = at organoid centre; ~0.5 = at
%                              organoid edge; >0.5 = beyond edge of an ideal
%                              circular organoid (organoids are rarely perfect
%                              circles, so values slightly above 0.5 are expected).
%
%   Dependencies: readNPY.m  (github.com/kwikteam/npy-matlab)
%                 parseImageID.m

%% --- Build organoid mask lookup: ImageID -> npy filepath ---
orgFiles = dir(fullfile(organoidMaskDir, '*_masks.npy'));
if isempty(orgFiles)
    error('No _masks.npy files found in organoid folder: %s', organoidMaskDir);
end

organoidLookup = containers.Map();
for a = 1:numel(orgFiles)
    aID = parseImageID(orgFiles(a).name);
    organoidLookup(char(aID)) = fullfile(organoidMaskDir, orgFiles(a).name);
end

%% --- Process nuclei mask files ---
nucFiles = dir(fullfile(nucleiMaskDir, '*_masks.npy'));
if isempty(nucFiles)
    error('No _masks.npy files found in nuclei folder: %s', nucleiMaskDir);
end

allRows = {};

for f = 1:numel(nucFiles)
    nucFname = nucFiles(f).name;
    nucFpath = fullfile(nucleiMaskDir, nucFname);
    imageID  = parseImageID(nucFname);
    imgKey   = char(imageID);

    fprintf('Processing nuclei: %s\n', nucFname);

    % Load nuclei mask (H x W, labels 1..N, 0 = background).
    % Force to double so regionprops treats it as a LABEL MATRIX, not a
    % binary image (see buildOrganoidTable for the full rationale).
    nucMask = double(readNPY(nucFpath));

    % Skip empty nuclei masks — no labelled objects means nothing to process.
    if max(nucMask(:)) == 0
        fprintf('  [SKIP] %s contains no nuclei (empty mask) — skipped.\n', nucFname);
        continue;
    end

    % Load corresponding organoid mask for this image
    if isKey(organoidLookup, imgKey)
        orgMask    = double(readNPY(organoidLookup(imgKey)));
        hasOrgMask = true;

        % Pre-compute organoid centroids and areas once — used later to
        % measure each matched nucleus's normalised distance from the
        % centre of its parent organoid.
        orgProps = regionprops(orgMask, 'Centroid', 'Area');
    else
        warning('No organoid mask found for ImageID: %s — OrganoidID will be unmatched.', imgKey);
        orgMask    = zeros(size(nucMask), 'uint16');
        hasOrgMask = false;
        orgProps   = [];
    end

    % Get nucleus region properties
    props   = regionprops(nucMask, 'Area', 'Centroid', 'BoundingBox', ...
                                    'Perimeter', 'Eccentricity', 'Solidity');
    nNuclei = numel(props);

    for n = 1:nNuclei
        % Defensive check: same gapped-label issue as buildOrganoidTable —
        % regionprops returns an entry for every label up to max(mask(:)),
        % even those with zero pixels. Check ALL properties used below.
        if isempty(props(n).Area)         || isempty(props(n).Centroid)     || ...
           isempty(props(n).BoundingBox)  || isempty(props(n).Perimeter)    || ...
           isempty(props(n).Eccentricity) || isempty(props(n).Solidity)
            fprintf('  [SKIP] Nucleus label %d has no/partial pixels (gap in numbering) — skipped.\n', n);
            continue;
        end

        nucleusNumber = uint16(n);
        nucleusID     = sprintf('%s_nuc%04d', char(imageID), nucleusNumber);

        % Spatial match: look up which organoid label the nucleus centroid falls in
        cx = max(1, min(round(props(n).Centroid(1)), size(orgMask, 2)));
        cy = max(1, min(round(props(n).Centroid(2)), size(orgMask, 1)));

        orgLabel   = orgMask(cy, cx);
        matched    = false;
        organoidID = missing;
        distNorm   = NaN;   % NaN when nucleus is not inside any organoid

        if hasOrgMask && orgLabel > 0
            organoidID = string(sprintf('%s_org%04d', char(imageID), orgLabel));
            matched    = true;

            % Distance from nucleus centroid to organoid centroid,
            % normalised by the organoid's equivalent diameter
            % (diameter of a circle with the same area).
            % This makes the metric size-invariant across organoids.
            if orgLabel <= numel(orgProps)
                orgCentroid = orgProps(orgLabel).Centroid;
                orgArea     = orgProps(orgLabel).Area;
                if orgArea > 0
                    equivDiameter = 2 * sqrt(orgArea / pi);
                    dx = props(n).Centroid(1) - orgCentroid(1);
                    dy = props(n).Centroid(2) - orgCentroid(2);
                    distNorm = sqrt(dx^2 + dy^2) / equivDiameter;
                end
            end
        end

        bbox = props(n).BoundingBox;

        row = {nucleusID, organoidID, imageID, nucleusNumber, ...
               props(n).Area, ...
               props(n).Centroid(1), props(n).Centroid(2), ...
               bbox(1), bbox(2), bbox(3), bbox(4), ...
               props(n).Perimeter, ...
               props(n).Eccentricity, ...
               props(n).Solidity, ...
               matched, distNorm};

        allRows(end+1, :) = row; %#ok<AGROW>
    end
end

%% --- Assemble table ---
varNames = {'NucleusID', 'OrganoidID', 'ImageID', 'NucleusNumber', ...
            'Area', 'Centroid_X', 'Centroid_Y', ...
            'BBox_X', 'BBox_Y', 'BBox_W', 'BBox_H', ...
            'Perimeter', 'Eccentricity', 'Solidity', ...
            'OrganoidMatched', 'DistToOrgCentre_Norm'};

if isempty(allRows)
    error(['No nuclei found across any mask file. All masks may be empty. ' ...
           'Check preprocessMasks.m / removeBorders.m.']);
end

nucleiTable = cell2table(allRows, 'VariableNames', varNames);
nucleiTable.NucleusID = string(nucleiTable.NucleusID);
nucleiTable.ImageID   = string(nucleiTable.ImageID);

% Robustly convert numeric/logical columns — cell2table may leave these as
% cell columns or already-converted arrays depending on entry uniformity.
if iscell(nucleiTable.NucleusNumber)
    nucleiTable.NucleusNumber = uint16(cell2mat(nucleiTable.NucleusNumber));
else
    nucleiTable.NucleusNumber = uint16(nucleiTable.NucleusNumber);
end

if iscell(nucleiTable.OrganoidMatched)
    nucleiTable.OrganoidMatched = logical(cell2mat(nucleiTable.OrganoidMatched));
else
    nucleiTable.OrganoidMatched = logical(nucleiTable.OrganoidMatched);
end

nUnmatched = sum(~nucleiTable.OrganoidMatched);
fprintf('Nuclei table complete: %d nuclei (%d not matched to any organoid).\n', ...
        height(nucleiTable), nUnmatched);
if nUnmatched > 0
    fprintf('  Tip: unmatched nuclei are typically at image edges or between organoids.\n');
end
end
