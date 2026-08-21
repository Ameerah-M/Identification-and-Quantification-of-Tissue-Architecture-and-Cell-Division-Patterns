function summary = exportMasks(options)
% EXPORTMASKS  Convert Cellpose _seg.npy files to MATLAB-readable _masks.npy.
%
%   MATLAB wrapper around export_masks.py — calls Python to extract just the
%   mask array from each Cellpose _seg.npy file and save it as a plain
%   _masks.npy that readNPY.m can load directly.
%
%   This removes the manual command-line step previously required before
%   building the organoid/nuclei tables.
%
%   USAGE:
%     exportMasks()          % fully interactive — folder browsers open
%     exportMasks(options)   % supply any/all paths in an options struct
%
%   OPTIONS (struct, all optional):
%     .input_dir      Folder containing Cellpose *_seg.npy files.
%                     If omitted, a folder browser opens.
%     .output_dir     Folder to write *_masks.npy files.
%                     If omitted, a folder browser opens.
%     .python_script  Path to export_masks.py.
%                     If omitted, a file browser opens.
%
%   OUTPUT:
%     summary - struct with fields:
%                 .converted  number of files converted
%                 .skipped    number of files skipped (errors)
%                 .files      cell array of output _masks.npy paths
%                 .details    cell array of per-file status strings
%
%   Dependencies: export_masks.py, a configured MATLAB–Python environment.

    %% ── Defaults ────────────────────────────────────────────────────────
    if nargin < 1, options = struct(); end
    if ~isfield(options, 'input_dir'),     options.input_dir     = ''; end
    if ~isfield(options, 'output_dir'),    options.output_dir    = ''; end
    if ~isfield(options, 'python_script'), options.python_script = ''; end

    fprintf('==============================================\n');
    fprintf('  Export Cellpose Masks (_seg.npy -> _masks.npy)\n');
    fprintf('  %s\n', datetime('now'));
    fprintf('==============================================\n\n');

    %% ── Interactive: input folder ───────────────────────────────────────
    if isempty(options.input_dir) || ~isfolder(options.input_dir)
        fprintf('Select the folder containing Cellpose *_seg.npy files...\n');
        d = uigetdir('', 'Select folder: Cellpose _seg.npy files');
        if isequal(d, 0), error('No input folder selected. Exiting.'); end
        options.input_dir = d;
    end
    fprintf('Input folder  : %s\n', options.input_dir);

    %% ── Interactive: output folder ──────────────────────────────────────
    if isempty(options.output_dir) || ~isfolder(options.output_dir)
        fprintf('Select the OUTPUT folder for *_masks.npy files...\n');
        d = uigetdir(options.input_dir, 'Select output folder for _masks.npy');
        if isequal(d, 0), error('No output folder selected. Exiting.'); end
        options.output_dir = d;
    end
    fprintf('Output folder : %s\n', options.output_dir);

    %% ── Interactive: Python script ──────────────────────────────────────
    if isempty(options.python_script) || ~isfile(options.python_script)
        fprintf('Select export_masks.py...\n');
        [pname, pdir] = uigetfile( ...
            {'*.py', 'Python Scripts (*.py)'; '*.*', 'All Files (*.*)'}, ...
            'Select export_masks.py');
        if isequal(pname, 0), error('No Python script selected. Exiting.'); end
        options.python_script = fullfile(pdir, pname);
    end
    fprintf('Python script : %s\n\n', options.python_script);

    %% ── Pre-flight: count _seg.npy files ────────────────────────────────
    segFiles = dir(fullfile(options.input_dir, '*_seg.npy'));
    if isempty(segFiles)
        error('No *_seg.npy files found in: %s', options.input_dir);
    end
    fprintf('Found %d *_seg.npy file(s) to convert.\n\n', numel(segFiles));

    %% ── Add Python script folder to MATLAB Python path ──────────────────
    scriptFolder = fileparts(options.python_script);
    if ~isempty(scriptFolder) && ...
       ~any(cellfun(@(p) strcmp(p, scriptFolder), cell(py.sys.path())))
        py.sys.path().insert(int32(0), scriptFolder);
    end

    %% ── Call Python ─────────────────────────────────────────────────────
    % Import and reload so edits to export_masks.py take effect without
    % restarting MATLAB (same pattern as segmentWithCellpose).
    fprintf('── Converting ───────────────────────────────────\n');
    mod = py.importlib.import_module('export_masks');
    py.importlib.reload(mod);

    pySummary = mod.export_masks_matlab(options.input_dir, options.output_dir);
    fprintf('─────────────────────────────────────────────────\n\n');

    %% ── Convert Python dict -> MATLAB struct ────────────────────────────
    summary = struct();
    summary.converted = double(pySummary{'converted'});
    summary.skipped   = double(pySummary{'skipped'});

    % Convert Python lists to MATLAB cell arrays of char
    pyFiles   = pySummary{'files'};
    pyDetails = pySummary{'details'};
    summary.files   = cellfun(@char, cell(pyFiles),   'UniformOutput', false);
    summary.details = cellfun(@char, cell(pyDetails), 'UniformOutput', false);

    %% ── Summary ─────────────────────────────────────────────────────────
    fprintf('── Summary ──────────────────────────────────────\n');
    fprintf('Converted : %d\n', summary.converted);
    fprintf('Skipped   : %d\n', summary.skipped);
    fprintf('Output    : %s\n', options.output_dir);
    fprintf('─────────────────────────────────────────────────\n');

    if summary.skipped > 0
        fprintf('\n[WARN] %d file(s) were skipped. Details:\n', summary.skipped);
        for i = 1:numel(summary.details)
            if contains(summary.details{i}, 'ERROR')
                fprintf('  %s\n', summary.details{i});
            end
        end
    end

    fprintf('\nDone: %s\n', datetime('now'));
end
