function runPipeline()
% RUNPIPELINE  Menu-driven entry point for the organoid mitosis pipeline.
%
%   Takes two folders of images — organoid/actin and nuclei — and produces
%   two master tables: one row per nucleus with its predicted class, and one
%   row per organoid with aggregated mitotic statistics.
%
%   EXPECTED INPUT — two supported layouts
%
%     TWO FOLDERS   One folder per channel. The FOLDER NAME selects the
%                   Cellpose model, so the folders may be chosen in either
%                   order and cannot be swapped by mistake.
%
%                     actin/   sample - Z=0 T=0 C=1.tif
%                     nuclei/  sample - Z=0 T=0 C=0.tif
%
%     ONE FOLDER    Both channels together. The FILENAME TAG selects the
%                   model. Untagged files are skipped, never guessed at.
%
%                     images/  sample_A.tif
%                     images/  sample_N.tif
%
%     In both layouts images are then paired by ImageID (see parseImageID),
%     which strips the extension, any _seg/_masks suffix, a Leica ' C=<n>'
%     marker and a channel tag — so pairing works whether your files are
%     tagged, Leica-named, or identically named in the two folders.
%
%     Folder names and tags are configurable at the top of this file.
%
%   BUNDLED RESOURCES (found automatically, relative to this file)
%     models/cpsam_actin_3.5     Cellpose model for organoid/actin channel
%     models/cpsam_nucleo_model  Cellpose model for nuclei channel
%     models/classifier.mat      Trained EfficientNet-B0 nucleus classifier
%     python/run_cpsam.py        Cellpose runner
%     python/export_masks.py     _seg.npy -> _masks.npy converter
%
%   OUTPUT (created under the chosen output folder)
%     tables/organoidTable.csv        geometry per organoid
%     tables/nucleiTable.csv          geometry per nucleus
%     results/masterNucleiTable.csv   nuclei + predicted class
%     results/masterOrganoidTable.csv organoids + mitotic index
%     results/summary.txt             run summary
%     results/overlays/overlay_*.png  per-image colour-coded overlay
%
%   MASK NAMING
%     Segmentation writes a genuine Cellpose '<ImageID>_seg.npy' — reloadable
%     in the Cellpose GUI for manual correction — and step 4 converts these
%     to '<ImageID>_masks.npy' for MATLAB. The ImageID is imposed at write
%     time via run_cpsam.py's output_basename argument, because the default
%     naming embeds the model label, which differs between channels and
%     would stop the two channels of one acquisition from linking.
%
%   USAGE
%     runPipeline

%% ── Configuration ────────────────────────────────────────────────────────
% Channel tags. Used to SELECT THE MODEL in the one-folder layout, and
% stripped when deriving the ImageID in both layouts.
TAG_ACTIN  = '_A';
TAG_NUCLEI = '_N';

% Accepted folder names in the two-folder layout. The folder name selects the
% model, so the folders can be chosen in either order. Matched case-insensitively.
FOLDER_ACTIN  = {'actin'};
FOLDER_NUCLEI = {'nuclei'};

% Crop protocol — must match the training pipeline exactly. Do not change
% these without retraining: they define the input distribution the model saw.
CROP.outputSize = [64 64];
CROP.padding    = 10;
CROP.modelInput = [224 224 3];

% Save a colour-coded overlay per image showing each nucleus outlined by its
% predicted class.
SAVE_OVERLAYS = true;

% Cellpose parameters. diameter 0 auto-estimates and cellprob 0 is the
% neutral threshold — the custom models handle both. flow_threshold stays at
% Cellpose's default 0.4: setting it to 0 would disable the flow-consistency
% filter entirely, so poorly-formed objects would no longer be discarded.
SEG.diameter       = 0;
SEG.flow_threshold = 0.4;
SEG.cellprob       = 0;
SEG.use_gpu        = true;

%% ── Session state ────────────────────────────────────────────────────────
S = initSession(TAG_ACTIN, TAG_NUCLEI, FOLDER_ACTIN, FOLDER_NUCLEI, ...
                CROP, SAVE_OVERLAYS, SEG);

%% ── Menu loop ────────────────────────────────────────────────────────────
while true
    showMenu(S);
    choice = strtrim(input('  Select an option: ', 's'));

    try
        switch choice
            case '1', S = stepConfigure(S);
            case '2', S = stepSelectFolders(S);
            case '3', S = stepSegment(S);
            case '4', S = stepExportMasks(S);
            case '5', S = stepPreprocess(S);
            case '6', S = stepBuildTables(S);
            case '7', S = stepClassify(S);
            case '8', S = stepMerge(S);
            case '9'
                if ~S.done.config, S = stepConfigure(S); end
                S = stepSelectFolders(S);
                S = stepSegment(S);
                S = stepExportMasks(S);
                S = stepPreprocess(S);
                S = stepBuildTables(S);
                S = stepClassify(S);
                S = stepMerge(S);
            case '0'
                fprintf('\n  Exiting.\n\n'); return;
            otherwise
                fprintf('\n  [!] Not a valid option.\n');
        end
    catch ME
        fprintf('\n  [ERROR] %s\n', ME.message);
        fprintf('  Step aborted; returning to menu.\n');
    end
end
end


%% ═══════════════════════════════════════════════════════════════════════
%  SESSION AND MENU
%% ═══════════════════════════════════════════════════════════════════════

function S = initSession(tagA, tagN, folderA, folderN, crop, saveOverlays, seg)
S                   = struct();
S.tagActin          = tagA;
S.tagNuclei         = tagN;
S.channelTags       = {tagA, tagN};
S.folderNamesActin  = folderA;
S.folderNamesNuclei = folderN;
S.crop              = crop;
S.saveOverlays      = saveOverlays;
S.seg               = seg;
S.pkgRoot           = fileparts(mfilename('fullpath'));

S.actinDir  = '';
S.nucleiDir = '';
S.outputDir = '';
S.pairs     = [];

S.done = struct('config',false, 'folders',false, 'segment',false, ...
                'export',false, 'preprocess',false, 'tables',false, ...
                'classify',false, 'merge',false);

S.organoidTable = table();
S.nucleiTable   = table();
S.predictions   = table();

% Resource paths, resolved in step 1. Empty until then.
S.modelActin   = '';
S.modelNuclei  = '';
S.classifier   = '';
S.pyRunCpsam   = '';
S.pyExportMask = '';

S.configFile = fullfile(S.pkgRoot, 'pipelineConfig.mat');

fprintf('\n');
fprintf('==========================================================\n');
fprintf('  Organoid Mitosis Pipeline\n');
fprintf('  %s\n', datetime('now'));
fprintf('==========================================================\n');
fprintf('  Package root: %s\n\n', S.pkgRoot);

% Resolve resources without prompting: a previously saved configuration
% takes precedence, then anything bundled in the package folder. Step 1
% prompts only for what is still missing.
S = loadSavedConfig(S);
S = fillFromBundled(S);
S = reportResources(S);
end


function S = loadSavedConfig(S)
if ~isfile(S.configFile), return; end
try
    C = load(S.configFile, 'cfg');
    f = {'modelActin','modelNuclei','classifier','pyRunCpsam','pyExportMask'};
    n = 0;
    for i = 1:numel(f)
        if isfield(C.cfg, f{i}) && ~isempty(C.cfg.(f{i})) && exist(C.cfg.(f{i}), 'file')
            S.(f{i}) = C.cfg.(f{i});
            n = n + 1;
        end
    end
    if n > 0
        fprintf('  Loaded %d saved path(s) from pipelineConfig.mat\n', n);
    end
catch
    fprintf('  [WARN] pipelineConfig.mat could not be read; ignoring it.\n');
end
end


function S = fillFromBundled(S)
% Only fills entries still empty, so a saved config is never overwritten.
cand = { 'modelActin',   fullfile(S.pkgRoot,'models','cpsam_actin_3.5')
         'modelNuclei',  fullfile(S.pkgRoot,'models','cpsam_nucleo_model')
         'classifier',   fullfile(S.pkgRoot,'models','classifier.mat')
         'pyRunCpsam',   fullfile(S.pkgRoot,'python','run_cpsam.py')
         'pyExportMask', fullfile(S.pkgRoot,'python','export_masks.py') };
for i = 1:size(cand,1)
    if isempty(S.(cand{i,1})) && exist(cand{i,2}, 'file')
        S.(cand{i,1}) = cand{i,2};
    end
end
end


function S = reportResources(S)
items = { 'Actin model',     S.modelActin
          'Nuclei model',    S.modelNuclei
          'Classifier',      S.classifier
          'run_cpsam.py',    S.pyRunCpsam
          'export_masks.py', S.pyExportMask };
missing = 0;
for i = 1:size(items,1)
    p = items{i,2};
    if ~isempty(p) && exist(p,'file')
        fprintf('  [OK]      %-16s %s\n', items{i,1}, p);
    else
        fprintf('  [NEEDED]  %-16s (not set)\n', items{i,1});
        missing = missing + 1;
    end
end
S.done.config = (missing == 0);
if missing > 0
    fprintf('\n  %d resource(s) needed — run menu option 1.\n', missing);
end
fprintf('\n');
end


function checkResource(label, p)
if isfile(p) || isfolder(p)
    fprintf('  [OK]   %-16s %s\n', label, p);
else
    fprintf('  [MISSING] %-13s %s\n', label, p);
end
end

function showMenu(S)
fprintf('\n----------------------------------------------------------\n');
fprintf('  ORGANOID MITOSIS PIPELINE\n');
fprintf('----------------------------------------------------------\n');
fprintf('   1. Configure models + support files     %s\n', mk(S.done.config));
fprintf('   2. Select input/output folders          %s\n', mk(S.done.folders));
fprintf('   3. Segment images (Cellpose)            %s\n', mk(S.done.segment));
fprintf('   4. Export masks (_seg.npy -> _masks.npy)%s\n', mk(S.done.export));
fprintf('   5. Clean organoid masks (borders)       %s\n', mk(S.done.preprocess));
fprintf('   6. Build organoid + nuclei tables       %s\n', mk(S.done.tables));
fprintf('   7. Classify nuclei                      %s\n', mk(S.done.classify));
fprintf('   8. Merge into master tables             %s\n', mk(S.done.merge));
fprintf('\n');
fprintf('   9. Run the full pipeline (1-8)\n');
fprintf('   0. Exit\n');
fprintf('----------------------------------------------------------\n');
if ~isempty(S.pairs)
    fprintf('  %d image pair(s) loaded.\n', numel(S.pairs));
end
end


function s = mk(done)
if done, s = '  [done]'; else, s = ''; end
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 1 — CONFIGURE RESOURCES (once per installation)
%% ═══════════════════════════════════════════════════════════════════════

function S = stepConfigure(S)
% Resolve the two Cellpose models, the classifier and the two Python
% scripts. Prompts ONLY for what is still unset, each with a dialogue title
% naming exactly which resource is wanted — the previous version relied on
% segmentWithCellpose prompting per image, which asked repeatedly and gave
% no indication of which channel the model was for.
%
% The result can be saved to pipelineConfig.mat in the package folder, so
% this step is not needed again on this machine.

fprintf('\n--- Step 1: Configure models and support files ---\n');

specs = {
 'modelActin',   'ACTIN / organoid Cellpose model',  'model'
 'modelNuclei',  'NUCLEI Cellpose model',            'model'
 'classifier',   'Nucleus classifier (.mat)',        'mat'
 'pyRunCpsam',   'run_cpsam.py',                     'py'
 'pyExportMask', 'export_masks.py',                  'py'
};

startDir = S.pkgRoot;
for i = 1:size(specs,1)
    fld = specs{i,1}; label = specs{i,2}; kind = specs{i,3};

    if ~isempty(S.(fld)) && exist(S.(fld),'file')
        fprintf('  [OK]     %-32s %s\n', label, S.(fld));
        continue;
    end

    fprintf('  Select: %s\n', label);
    switch kind
        case 'mat', filt = {'*.mat','MAT-files (*.mat)'};
        case 'py',  filt = {'*.py', 'Python scripts (*.py)'};
        otherwise,  filt = {'*',    'All files (*.*)'};
    end

    [fn, fd] = uigetfile(filt, sprintf('Select %s', label), startDir);
    if isequal(fn,0)
        error('Configuration cancelled at: %s', label);
    end
    S.(fld) = fullfile(fd, fn);
    startDir = fd;                       % next prompt opens where this ended
    fprintf('  [SET]    %-32s %s\n', label, S.(fld));
end

% Guard against the two models being the same file — the failure mode seen
% when the model was chosen from an unlabelled per-image prompt.
if strcmp(S.modelActin, S.modelNuclei)
    warning(['The actin and nuclei models are the same file:\n  %s\n' ...
             'That is usually a mistake. Re-run option 1 to correct it.'], ...
             S.modelActin);
end

S.done.config = true;
fprintf('\n  All resources configured.\n');

if ~isfile(S.configFile)
    a = questdlg(['Save these paths so you do not have to select them ' ...
                  'again on this machine?'], 'Save configuration?', ...
                  'Save','Not now','Save');
    if strcmp(a,'Save'), saveConfig(S); end
else
    saveConfig(S);   % keep the existing file current
end
end


function saveConfig(S)
cfg = struct('modelActin',   S.modelActin,  ...
             'modelNuclei',  S.modelNuclei, ...
             'classifier',   S.classifier,  ...
             'pyRunCpsam',   S.pyRunCpsam,  ...
             'pyExportMask', S.pyExportMask); %#ok<NASGU>
try
    save(S.configFile, 'cfg');
    fprintf('  Saved to %s\n', S.configFile);
catch ME
    fprintf('  [WARN] Could not save configuration: %s\n', ME.message);
end
end


function requireConfig(S)
if ~S.done.config
    error('Run step 1 (configure models and support files) first.');
end
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 1 — FOLDERS AND PAIRING
%% ═══════════════════════════════════════════════════════════════════════

function S = stepSelectFolders(S)
% Two supported layouts:
%
%   TWO FOLDERS  one per channel. The FOLDER NAME selects the Cellpose model,
%                so the folders can be picked in either order.
%
%   ONE FOLDER   both channels together. The FILENAME TAG selects the model.
%
% In both layouts, images are then paired by ImageID.

fprintf('\n--- Step 2: Select input ---\n');

mode = questdlg( ...
    sprintf(['How are your two channels organised?\n\n' ...
             'TWO FOLDERS — one per channel, folders named\n' ...
             '   "%s"  and  "%s"\n\n' ...
             'ONE FOLDER — both channels together, filenames\n' ...
             '   ending "%s" (actin) or "%s" (nuclei)'], ...
             S.folderNamesActin{1}, S.folderNamesNuclei{1}, ...
             S.tagActin, S.tagNuclei), ...
    'Input layout', 'Two folders', 'One folder', 'Cancel', 'Two folders');

switch mode
    case 'Two folders', [aFiles, nFiles] = selectTwoFolders(S);
    case 'One folder',  [aFiles, nFiles] = selectOneFolder(S);
    otherwise,          error('Cancelled.');
end

fprintf('Select the OUTPUT folder...\n');
d = uigetdir(aFiles(1).folder, 'Select output folder');
if isequal(d,0), error('No output folder selected.'); end
S.outputDir = d;

sub = {'seg_actin','seg_nuclei','masks_actin','masks_nuclei', ...
       'masks_actin_clean','tables','results','results/overlays'};
for i = 1:numel(sub)
    q = fullfile(S.outputDir, sub{i});
    if ~isfolder(q), mkdir(q); end
end

S.pairs = pairImagesByID(aFiles, nFiles, S.channelTags);
if isempty(S.pairs)
    error(['No image pairs found. Actin and nuclei images must reduce to ' ...
           'the same ImageID — check the pairing report above.']);
end

S.done.folders = true;
fprintf('\n  Ready: %d pair(s).\n', numel(S.pairs));
end


function [aFiles, nFiles] = selectTwoFolders(S)
% Folder NAME decides the channel, so selection order does not matter.

fprintf('Select the FIRST channel folder...\n');
d1 = uigetdir(S.pkgRoot, 'Select a channel folder (actin or nuclei)');
if isequal(d1,0), error('No folder selected.'); end

fprintf('Select the SECOND channel folder...\n');
d2 = uigetdir(d1, 'Select the other channel folder');
if isequal(d2,0), error('No folder selected.'); end

c1 = channelFromFolderName(d1, S);
c2 = channelFromFolderName(d2, S);

if strcmp(c1, c2)
    error(['Both folders resolve to the "%s" channel. Select one actin ' ...
           'folder and one nuclei folder.'], c1);
end

if strcmp(c1,'actin'), actinDir = d1; nucleiDir = d2;
else,                  actinDir = d2; nucleiDir = d1;
end

fprintf('\n  actin  -> %s\n', actinDir);
fprintf('  nuclei -> %s\n', nucleiDir);

aFiles = listImages(actinDir);
nFiles = listImages(nucleiDir);
if isempty(aFiles), error('No .tif/.tiff images in: %s', actinDir);  end
if isempty(nFiles), error('No .tif/.tiff images in: %s', nucleiDir); end

fprintf('  %d actin image(s), %d nuclei image(s)\n', numel(aFiles), numel(nFiles));
end


function ch = channelFromFolderName(d, S)
% Match the folder's leaf name against the accepted names, case-insensitively.
[~, leaf] = fileparts(d);
leaf = lower(strtrim(leaf));

if any(strcmp(leaf, lower(S.folderNamesActin)))
    ch = 'actin';
elseif any(strcmp(leaf, lower(S.folderNamesNuclei)))
    ch = 'nuclei';
else
    error(['Folder "%s" is not a recognised channel name.\n' ...
           'Rename it to one of:\n' ...
           '  actin  : %s\n' ...
           '  nuclei : %s\n' ...
           'Or use the one-folder layout with filename tags instead.'], ...
           leaf, strjoin(S.folderNamesActin, ', '), ...
           strjoin(S.folderNamesNuclei, ', '));
end
end


function [aFiles, nFiles] = selectOneFolder(S)
% Filename TAG decides the channel. Untagged files cannot be assigned and
% are skipped with a warning rather than guessed at.

fprintf('Select the folder containing BOTH channels...\n');
d = uigetdir(S.pkgRoot, 'Select folder containing both channels');
if isequal(d,0), error('No folder selected.'); end

all = listImages(d);
if isempty(all), error('No .tif/.tiff images in: %s', d); end

isA = false(numel(all),1);
isN = false(numel(all),1);
for i = 1:numel(all)
    [~, base] = fileparts(all(i).name);
    isA(i) = endsWith(base, S.tagActin);
    isN(i) = endsWith(base, S.tagNuclei);
end

aFiles   = all(isA);
nFiles   = all(isN);
untagged = all(~isA & ~isN);

fprintf('\n  Folder: %s\n', d);
fprintf('  [OK]   actin  ("%s") : %d\n', S.tagActin,  numel(aFiles));
fprintf('  [OK]   nuclei ("%s") : %d\n', S.tagNuclei, numel(nFiles));
if ~isempty(untagged)
    fprintf('  [WARN] untagged (skipped) : %d\n', numel(untagged));
    for i = 1:min(5,numel(untagged)), fprintf('         %s\n', untagged(i).name); end
end

if isempty(aFiles)
    error('No files ending "%s" found — cannot identify the actin channel.', S.tagActin);
end
if isempty(nFiles)
    error('No files ending "%s" found — cannot identify the nuclei channel.', S.tagNuclei);
end
end


function f = listImages(d)
f = [dir(fullfile(d,'*.tif')); dir(fullfile(d,'*.tiff'))];
end


function pairs = pairImagesByID(aFiles, nFiles, tags)
% Pair actin and nuclei images by ImageID.
%
% parseImageID strips the extension, any _seg/_masks suffix, a Leica-style
% ' C=<n>' marker, and a channel tag — so the same acquisition yields the
% same key from either channel. The same function produces the ImageID in
% buildOrganoidTable and buildNucleiTable, so the pairing key and the table
% key are the same value by construction rather than by convention.

[aMap, aDup] = mapByID(aFiles, tags);
[nMap, nDup] = mapByID(nFiles, tags);

matched    = intersect(aMap.keys, nMap.keys);
actinOnly  = setdiff(aMap.keys, nMap.keys);   % organoids with no nuclei
nucleiOnly = setdiff(nMap.keys, aMap.keys);   % nuclei with no organoid

pairs = struct('key',{},'actinPath',{},'nucleiPath',{});
for i = 1:numel(matched)
    k = matched{i};
    pairs(end+1) = struct('key', k, ...
                          'actinPath',  aMap(k), ...
                          'nucleiPath', nMap(k)); %#ok<AGROW>
end

fprintf('\n  Pairing by ImageID:\n');
fprintf('    [OK]   matched pairs       : %d\n', numel(pairs));

if ~isempty(actinOnly)
    fprintf('    [WARN] actin with no nuclei : %d  (skipped)\n', numel(actinOnly));
    fprintf('           These would give organoids containing zero nuclei.\n');
    for i = 1:min(5,numel(actinOnly)), fprintf('           %s\n', actinOnly{i}); end
end
if ~isempty(nucleiOnly)
    fprintf('    [WARN] nuclei with no actin : %d  (skipped)\n', numel(nucleiOnly));
    fprintf('           These nuclei could not be assigned to an organoid.\n');
    for i = 1:min(5,numel(nucleiOnly)), fprintf('           %s\n', nucleiOnly{i}); end
end
if ~isempty(aDup) || ~isempty(nDup)
    fprintf('    [WARN] ambiguous ImageIDs   : %d\n', numel(aDup)+numel(nDup));
    fprintf('           Two files reduced to one ImageID; the first was kept.\n');
    allDup = [aDup, nDup];
    for i = 1:min(5,numel(allDup)), fprintf('           %s\n', allDup{i}); end
end
if ~isempty(pairs)
    fprintf('    Example key: "%s"\n', pairs(1).key);
end
end


function [m, dup] = mapByID(files, tags)
m = containers.Map(); dup = {};
for i = 1:numel(files)
    k = parseImageID(files(i).name, tags);
    p = fullfile(files(i).folder, files(i).name);
    if isKey(m, k)
        [~, prev] = fileparts(m(k));
        dup{end+1} = sprintf('%s  <-  %s, %s', k, prev, files(i).name); %#ok<AGROW>
    else
        m(k) = p;
    end
end
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 2 — SEGMENTATION
%% ═══════════════════════════════════════════════════════════════════════

function S = stepSegment(S)
requireConfig(S); requireFolders(S);
fprintf('\n--- Step 3: Cellpose segmentation ---\n');
fprintf('  %d pair(s). This is the slowest step.\n', numel(S.pairs));
fprintf('  actin  model : %s\n', S.modelActin);
fprintf('  nuclei model : %s\n', S.modelNuclei);
fprintf('  diameter %g, flow %g, cellprob %g, gpu %d\n\n', ...
        S.seg.diameter, S.seg.flow_threshold, S.seg.cellprob, S.seg.use_gpu);

nFail = 0;
for i = 1:numel(S.pairs)
    p = S.pairs(i);
    fprintf('[%d/%d] %s\n', i, numel(S.pairs), p.key);

    chans = { 'ACTIN',  p.actinPath,  S.modelActin,  'seg_actin'
              'NUCLEI', p.nucleiPath, S.modelNuclei, 'seg_nuclei' };

    for c = 1:size(chans,1)
        [label, imgPath, model, segSub] = chans{c,:};

        % output_basename forces the output to '<ImageID>_seg.npy'. Without
        % it, run_cpsam.py embeds the model label in the filename, and since
        % the label differs between channels the two channels of the same
        % acquisition would yield different ImageIDs and never link up.
        opt = struct('model',           model, ...
                     'diameter',        S.seg.diameter, ...
                     'flow_threshold',  S.seg.flow_threshold, ...
                     'cellprob',        S.seg.cellprob, ...
                     'use_gpu',         S.seg.use_gpu, ...
                     'python_script',   S.pyRunCpsam, ...
                     'output_dir',      fullfile(S.outputDir, segSub), ...
                     'output_basename', p.key);
        try
            segmentWithCellpose(imgPath, opt);
        catch ME
            fprintf('   [WARN] %s segmentation failed: %s\n', label, ME.message);
            nFail = nFail + 1;
            continue;
        end

        % Verify the canonical name was produced. If output_basename did not
        % reach Python, the file carries the model label instead, the two
        % channels get different ImageIDs, and every later step fails with a
        % confusing "mask not found". Catch it here where the cause is clear.
        expected = fullfile(S.outputDir, segSub, [p.key '_seg.npy']);
        if ~isfile(expected)
            [~, ib] = fileparts(imgPath);
            stray = dir(fullfile(S.outputDir, segSub, [ib '*_seg.npy']));
            if ~isempty(stray)
                error(['Segmentation wrote "%s"\n' ...
                       'but the pipeline expects "%s_seg.npy".\n\n' ...
                       'The output_basename argument is not reaching ' ...
                       'run_cpsam.py. Check that segmentWithCellpose.m is ' ...
                       'the updated version: it must define ' ...
                       'options.output_basename and pass pyBaseName as the ' ...
                       '8th argument to cpsam.run_cpsam.'], ...
                       stray(1).name, p.key);
            else
                fprintf('   [WARN] %s: no seg file produced.\n', label);
                nFail = nFail + 1;
            end
        end
    end
end

if nFail > 0
    fprintf('\n  [WARN] %d channel(s) failed. Later steps skip images whose\n', nFail);
    fprintf('         masks are missing.\n');
end

S.done.segment = true;
fprintf('\n  Segmentation complete.\n');
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 4 — EXPORT MASKS
%% ═══════════════════════════════════════════════════════════════════════

function S = stepExportMasks(S)
requireConfig(S); requireFolders(S);
fprintf('\n--- Step 4: Export masks (_seg.npy -> _masks.npy) ---\n');

pairsOfDirs = { 'actin',  'seg_actin',  'masks_actin'
                'nuclei', 'seg_nuclei', 'masks_nuclei' };

for i = 1:size(pairsOfDirs,1)
    fprintf('  %s channel...\n', pairsOfDirs{i,1});
    o = struct('input_dir',     fullfile(S.outputDir, pairsOfDirs{i,2}), ...
               'output_dir',    fullfile(S.outputDir, pairsOfDirs{i,3}), ...
               'python_script', S.pyExportMask);
    exportMasks(o);
end

S.done.export = true;
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 4 — CLEAN ORGANOID MASKS
%% ═══════════════════════════════════════════════════════════════════════

function S = stepPreprocess(S)
requireFolders(S);
fprintf('\n--- Step 5: Clean organoid masks (remove border-touching) ---\n');
preprocessMasks(fullfile(S.outputDir,'masks_actin'), ...
                fullfile(S.outputDir,'masks_actin_clean'));
S.done.preprocess = true;
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 5 — BUILD TABLES
%% ═══════════════════════════════════════════════════════════════════════

function S = stepBuildTables(S)
requireFolders(S);
fprintf('\n--- Step 6: Build tables ---\n');

orgDir = fullfile(S.outputDir,'masks_actin_clean');
nucDir = fullfile(S.outputDir,'masks_nuclei');

S.organoidTable = buildOrganoidTable(orgDir);
S.nucleiTable   = buildNucleiTable(nucDir, orgDir);

writetable(S.organoidTable, fullfile(S.outputDir,'tables','organoidTable.csv'));
writetable(S.nucleiTable,   fullfile(S.outputDir,'tables','nucleiTable.csv'));

S.done.tables = true;
fprintf('\n  Saved to %s\n', fullfile(S.outputDir,'tables'));
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 6 — CLASSIFY NUCLEI
%% ═══════════════════════════════════════════════════════════════════════

function S = stepClassify(S)
requireConfig(S); requireFolders(S);
fprintf('\n--- Step 7: Classify nuclei ---\n');

if ~isfile(S.classifier)
    error('Classifier not found: %s', S.classifier);
end
net = loadNetwork(S.classifier);
classNames = string(net.Layers(end).Classes);
fprintf('  Classes: %s\n', strjoin(classNames, ', '));

nucMaskDir = fullfile(S.outputDir,'masks_nuclei');
rows = {};

for i = 1:numel(S.pairs)
    p = S.pairs(i);
    maskPath = fullfile(nucMaskDir, [p.key '_masks.npy']);

    if ~isfile(maskPath)
        fprintf('  [SKIP] %s — no nuclei mask.\n', p.key);
        continue;
    end

    % ImageID is derived the SAME way buildNucleiTable derives it, so the
    % merge key in step 7 is guaranteed to line up.
    imageID = string(parseImageID(maskPath, S.channelTags));

    [crops, nucNums] = cropNuclei(p.nucleiPath, maskPath, S.crop);
    if isempty(nucNums)
        fprintf('  [SKIP] %s — no nuclei found.\n', p.key);
        continue;
    end

    [preds, scores] = classifyCrops(net, crops, S.crop);

    for k = 1:numel(nucNums)
        rows(end+1,:) = {imageID, nucNums(k), string(preds(k)), ...
                         max(scores(k,:))}; %#ok<AGROW>
    end

    nMit = sum(preds == 'mitotic');
    fprintf('  [%d/%d] %-30s %4d nuclei, %3d mitotic\n', ...
            i, numel(S.pairs), p.key, numel(nucNums), nMit);

    if S.saveOverlays
        outPath = fullfile(S.outputDir, 'results', 'overlays', ...
                           sprintf('overlay_%s.png', matlab.lang.makeValidName(p.key)));
        try
            makeOverlay(p.nucleiPath, maskPath, nucNums, preds, ...
                        classNames, outPath, p.key, nMit);
        catch ME
            fprintf('         [WARN] overlay failed: %s\n', ME.message);
        end
    end
end

if isempty(rows)
    error('No nuclei were classified.');
end

S.predictions = table( ...
    string(rows(:,1)), double(cell2mat(rows(:,2))), ...
    string(rows(:,3)), double(cell2mat(rows(:,4))), ...
    'VariableNames', {'ImageID','NucleusNumber','PredictedClass','Confidence'});

S.done.classify = true;
fprintf('\n  Classified %d nuclei across %d image(s).\n', ...
        height(S.predictions), numel(unique(S.predictions.ImageID)));

for c = 1:numel(classNames)
    n = sum(S.predictions.PredictedClass == classNames(c));
    fprintf('    %-16s : %d (%.1f%%)\n', classNames(c), n, ...
            n/height(S.predictions)*100);
end
end

function [crops, nucNums] = cropNuclei(imgPath, maskPath, crop)
% Crop every nucleus using the EXACT training protocol:
%   im2double -> imadjust (WHOLE image) -> crop with padding -> resize -> uint8
% imadjust is applied before cropping, not per-crop; doing it per-crop would
% contrast-stretch each nucleus independently and shift the distribution.

raw = imread(imgPath);
if size(raw,3) > 1, raw = raw(:,:,1); end
img  = imadjust(im2double(raw));
mask = double(readNPY(maskPath));
[H,W] = size(mask);

n = double(max(mask(:)));
if n == 0, crops = []; nucNums = []; return; end

crops   = zeros(crop.outputSize(1), crop.outputSize(2), 1, n, 'uint8');
nucNums = zeros(n,1);
valid   = false(n,1);

for k = 1:n
    nm = (mask == k);
    if ~any(nm(:)), continue; end
    pr = regionprops(nm, 'BoundingBox');
    if isempty(pr), continue; end
    bb = pr(1).BoundingBox;

    x1 = max(1, floor(bb(1))           - crop.padding);
    y1 = max(1, floor(bb(2))           - crop.padding);
    x2 = min(W, floor(bb(1)+bb(3)) + 1 + crop.padding);
    y2 = min(H, floor(bb(2)+bb(4)) + 1 + crop.padding);

    crops(:,:,1,k) = im2uint8(imresize(img(y1:y2, x1:x2), crop.outputSize));
    nucNums(k)     = k;
    valid(k)       = true;
end

crops   = crops(:,:,1,valid);
nucNums = nucNums(valid);
end

function [preds, scores] = classifyCrops(net, crops, crop)
[preds, scores] = classify(net, ...
    augmentedImageDatastore(crop.modelInput, crops, ...
                            'ColorPreprocessing','gray2rgb'));
end


%% ═══════════════════════════════════════════════════════════════════════
%  STEP 7 — MERGE
%% ═══════════════════════════════════════════════════════════════════════

function S = stepMerge(S)
if isempty(S.nucleiTable) || isempty(S.predictions)
    error('Run steps 6 and 7 first.');
end
fprintf('\n--- Step 8: Merge into master tables ---\n');

% ---- Verify the join key before relying on it -------------------------
% ImageID must be derived identically on both sides. If it is not, the join
% silently produces a table of empty predictions, which looks like a
% segmentation failure rather than a naming problem. Check it explicitly.
idsTable = unique(S.nucleiTable.ImageID);
idsPred  = unique(S.predictions.ImageID);
overlap  = intersect(idsTable, idsPred);

fprintf('  ImageID check: %d in nucleiTable, %d in predictions, %d shared\n', ...
        numel(idsTable), numel(idsPred), numel(overlap));

if isempty(overlap)
    error(['ImageID mismatch — no shared keys between nucleiTable and ' ...
           'predictions, so nothing would join.\n' ...
           'Example from nucleiTable : "%s"\n' ...
           'Example from predictions : "%s"\n' ...
           'Both should come from parseImageID on the same mask filename. ' ...
           'Check that parseImageID strips your channel tags.'], ...
           idsTable(1), idsPred(1));
elseif numel(overlap) < numel(idsTable)
    fprintf('  [WARN] %d image(s) in nucleiTable have no predictions.\n', ...
            numel(idsTable) - numel(overlap));
end

% ---- Master nuclei table: geometry + predicted class -------------------
% Both tables are one row per nucleus; OrganoidID already lives in
% nucleiTable as a foreign key, so the join is one-to-one on
% (ImageID, NucleusNumber).
N = S.nucleiTable;
N.NucleusNumber = double(N.NucleusNumber);

master = outerjoin(N, S.predictions, ...
    'Keys', {'ImageID','NucleusNumber'}, ...
    'MergeKeys', true, 'Type', 'left');

nMissing = sum(ismissing(master.PredictedClass));
if nMissing > 0
    fprintf('  [WARN] %d nucleus/nuclei had no prediction (left blank).\n', nMissing);
end

% ---- Master organoid table: geometry + aggregated mitotic statistics ----
O = S.organoidTable;
nOrg = height(O);
O.NucleiCount        = zeros(nOrg,1);
O.MitoticCount       = zeros(nOrg,1);
O.MitoticIndex_Pct   = nan(nOrg,1);
O.MeanMitoticDist    = nan(nOrg,1);
O.MeanNonMitoticDist = nan(nOrg,1);

hasDist = ismember('DistToOrgCentre_Norm', master.Properties.VariableNames);

for i = 1:nOrg
    sel = master.OrganoidID == O.OrganoidID(i);
    if ~any(sel), continue; end
    sub = master(sel, :);

    O.NucleiCount(i)  = height(sub);
    isMit             = sub.PredictedClass == "mitotic";
    O.MitoticCount(i) = sum(isMit);
    O.MitoticIndex_Pct(i) = O.MitoticCount(i) / height(sub) * 100;

    if hasDist
        if any(isMit)
            O.MeanMitoticDist(i) = mean(sub.DistToOrgCentre_Norm(isMit), 'omitnan');
        end
        if any(~isMit)
            O.MeanNonMitoticDist(i) = mean(sub.DistToOrgCentre_Norm(~isMit), 'omitnan');
        end
    end
end

resDir = fullfile(S.outputDir,'results');
writetable(master, fullfile(resDir,'masterNucleiTable.csv'));
writetable(O,      fullfile(resDir,'masterOrganoidTable.csv'));

% ---- Summary ------------------------------------------------------------
nUnmatched = sum(~master.OrganoidMatched);
txt = {
    sprintf('Organoid Mitosis Pipeline — run summary')
    sprintf('%s', datetime('now'))
    ''
    sprintf('Image pairs processed : %d', numel(S.pairs))
    sprintf('Organoids             : %d', nOrg)
    sprintf('Nuclei                : %d', height(master))
    sprintf('  matched to organoid : %d', height(master)-nUnmatched)
    sprintf('  unmatched           : %d', nUnmatched)
    ''
    sprintf('Mitotic nuclei        : %d', sum(master.PredictedClass=="mitotic"))
    sprintf('Overall mitotic index : %.2f%%', ...
            sum(master.PredictedClass=="mitotic")/height(master)*100)
    };
fid = fopen(fullfile(resDir,'summary.txt'),'w');
fprintf(fid, '%s\n', txt{:});
fclose(fid);

S.done.merge = true;

fprintf('\n  Organoids : %d\n', nOrg);
fprintf('  Nuclei    : %d  (%d unmatched to any organoid)\n', ...
        height(master), nUnmatched);
fprintf('  Mitotic   : %d  (%.2f%% overall)\n', ...
        sum(master.PredictedClass=="mitotic"), ...
        sum(master.PredictedClass=="mitotic")/height(master)*100);
fprintf('\n  Saved to %s\n', resDir);
end


%% ═══════════════════════════════════════════════════════════════════════
%  OVERLAY
%% ═══════════════════════════════════════════════════════════════════════

function makeOverlay(imgPath, nucMaskPath, nucNums, preds, ...
                     classNames, outPath, keyStr, nMitotic)
% Colour-coded overlay: every nucleus outlined by its predicted class.
%
% Outlines are composited per CLASS rather than per nucleus. bwperim on one
% combined mask costs the same regardless of how many nuclei it contains, so
% an image with 1000+ nuclei renders in about the same time as one with 50.

CLASS_COLOURS = containers.Map( ...
    {'mitotic','non_mitotic','miscellaneous'}, ...
    {[255 60 60], [60 150 255], [255 205 60]});

% Background: same imadjust the classifier saw, so the overlay shows what
% the model was actually looking at.
raw = imread(imgPath);
if size(raw,3) > 1, raw = raw(:,:,1); end
gray = im2uint8(imadjust(im2double(raw)));
rgb  = repmat(gray, 1, 1, 3);

nucMask = double(readNPY(nucMaskPath));

% One pass per class
counts = zeros(numel(classNames),1);
for c = 1:numel(classNames)
    cname   = char(classNames(c));
    sel     = preds == classNames(c);
    counts(c) = sum(sel);
    if ~any(sel), continue; end

    if isKey(CLASS_COLOURS, cname), col = CLASS_COLOURS(cname);
    else,                           col = [200 200 200]; end

    e = imdilate(bwperim(ismember(nucMask, nucNums(sel))), strel('disk',1));
    for ch = 1:3
        layer = rgb(:,:,ch); layer(e) = col(ch); rgb(:,:,ch) = layer;
    end
end

% Render with a legend. Figure is invisible and closed immediately, so a
% batch run does not fill the screen with windows.
fig = figure('Visible','off','Position',[50 50 1100 1100]);
imshow(rgb); hold on;
title(sprintf('%s  —  %d nuclei, %d mitotic', keyStr, numel(nucNums), nMitotic), ...
      'Interpreter','none','FontSize',11,'FontWeight','bold');

h = gobjects(0); lab = {};
for c = 1:numel(classNames)
    if counts(c) == 0, continue; end
    cname = char(classNames(c));
    if isKey(CLASS_COLOURS, cname), col = CLASS_COLOURS(cname)/255;
    else,                           col = [0.78 0.78 0.78]; end
    h(end+1)   = plot(NaN, NaN, 's', 'MarkerFaceColor', col, ...
                      'MarkerEdgeColor', col, 'MarkerSize', 12); %#ok<AGROW>
    lab{end+1} = sprintf('%s (%d)', cname, counts(c)); %#ok<AGROW>
end
if ~isempty(h)
    legend(h, lab, 'TextColor','white', 'Color',[0 0 0 0.7], ...
           'Location','southeast', 'FontSize',9, 'Interpreter','none');
end

exportgraphics(fig, outPath, 'Resolution', 150);
close(fig);
end


%% ═══════════════════════════════════════════════════════════════════════
%  SHARED HELPERS
%% ═══════════════════════════════════════════════════════════════════════

function requireFolders(S)
if ~S.done.folders
    error('Run step 2 (select folders) first.');
end
end

function net = loadNetwork(p)
L = load(p);
if     isfield(L,'bestNet') && isfield(L.bestNet,'net'), net = L.bestNet.net;
elseif isfield(L,'net'),  net = L.net;
elseif isfield(L,'netA'), net = L.netA;
elseif isfield(L,'netB'), net = L.netB;
elseif isfield(L,'netC'), net = L.netC;
else
    error('No network found in %s. Fields: %s', p, strjoin(fieldnames(L), ', '));
end
end
