function imageID = parseImageID(filename, channelTags)
% PARSEIMAGEID  Extract the ImageID from a Cellpose mask filename.
%
%   The ImageID must be IDENTICAL for both channels of the same acquisition,
%   because it is the join key linking the organoid and nuclei tables. Any
%   channel marker in the filename therefore has to be stripped.
%
%   Two channel-marking conventions are handled:
%
%     Leica-style suffix     'name-Z=0 T=0 C=0_masks.npy'  ->  'name-Z=0 T=0'
%     Explicit channel tags  'name_A_masks.npy'            ->  'name'
%                            'name_N_masks.npy'            ->  'name'
%
%   USAGE:
%     imageID = parseImageID(filename)
%     imageID = parseImageID(filename, {'_A','_N'})
%
%   INPUTS:
%     filename    - mask filename (_seg.npy or _masks.npy), with or without
%                   a folder path
%     channelTags - optional cellstr of tags to strip from the end of the
%                   name. Default {'_A','_N'}. Pass {} to disable.
%
%   OUTPUT:
%     imageID     - char array, channel and suffix stripped

if nargin < 2
    channelTags = {'_A', '_N'};
end

% Strip folder path if present
[~, name, ext] = fileparts(filename);
fullname = [name ext];

% Remove the _seg.npy / _masks.npy suffix
fullname = regexprep(fullname, '_(seg|masks)\.npy$', '');

% Remove a Leica-style ' C=<digits>' channel suffix
fullname = regexprep(fullname, '\s+C=\d+$', '');

% Remove an explicit channel tag, if one is present at the end.
% Only the first matching tag is removed, so a base name that legitimately
% ends in a letter is not truncated further.
for t = 1:numel(channelTags)
    tag = channelTags{t};
    if ~isempty(tag) && endsWith(fullname, tag)
        fullname = extractBefore(fullname, strlength(fullname) - strlength(tag) + 1);
        break;
    end
end

imageID = char(fullname);
end
