function results = segmentWithCellpose(imagePath, options)
% segmentWithCellpose  Run any Cellpose model and return measurements.
%
%   All paths — including the model — can be selected interactively via
%   dialogue boxes. No manual path editing is required.
%
%   USAGE:
%     results = segmentWithCellpose()               % fully interactive
%     results = segmentWithCellpose(imagePath)       % supply image path only
%     results = segmentWithCellpose(imagePath, opts) % supply any/all options
%
%   INPUTS:
%     imagePath  - Full path to your .tif image (string).
%                  If omitted or empty, a file browser opens.
%
%     options    - Optional struct with fields:
%
%                  MODEL:
%                    .model            Built-in name ('cpsam','cyto3','cyto2',
%                                      'cyto','nuclei') or full path to a
%                                      custom model file.
%                                      If omitted, a selection dialogue opens.
%
%                  SEGMENTATION:
%                    .diameter         (default: 30)
%                    .flow_threshold   (default: 0.4)
%                    .cellprob         (default: 0.0)
%                    .use_gpu          (default: true)
%
%                  PATHS:
%                    .python_script    Path to run_cpsam.py
%                                      If omitted, a file browser opens.
%                    .output_dir       Folder to save masks and CSV.
%                                      If omitted, saved alongside the image.
%                    .output_basename  Base name for the output files, no
%                                      suffix or extension. Produces
%                                      '<basename>_seg.npy'. If omitted,
%                                      '<image>_<model>_seg.npy' is used.
%
%   OUTPUT:
%     results - Table with columns:
%               CellID, Area, Perimeter, Eccentricity,
%               MeanIntensity, Centroid_X, Centroid_Y, Model

    BUILTIN_MODELS = {'cpsam', 'cyto3', 'cyto2', 'cyto', 'nuclei'};

    %% ── Defaults ────────────────────────────────────────────────────
    if nargin < 2, options = struct(); end
    if nargin < 1, imagePath = '';    end

    if ~isfield(options, 'model'),          options.model          = ''; end
    if ~isfield(options, 'diameter'),       options.diameter       = 30; end
    if ~isfield(options, 'flow_threshold'), options.flow_threshold = 0.4; end
    if ~isfield(options, 'cellprob'),       options.cellprob       = 0.0; end
    if ~isfield(options, 'use_gpu'),        options.use_gpu        = true; end
    if ~isfield(options, 'python_script'),  options.python_script  = ''; end
    if ~isfield(options, 'output_dir'),     options.output_dir     = ''; end
    % Optional canonical base name for the output files. When set, Cellpose
    % writes '<output_basename>_seg.npy' instead of embedding the model
    % label in the name — which otherwise differs between channels.
    if ~isfield(options, 'output_basename'), options.output_basename = ''; end

    %% ── Interactive: select image file ──────────────────────────────
    if isempty(imagePath) || (~ischar(imagePath) && ~isstring(imagePath)) ...
            || ~isfile(imagePath)
        fprintf('Select your image file (.tif / .tiff)...\n');
        [fname, fdir] = uigetfile( ...
            {'*.tif;*.tiff', 'TIFF Images (*.tif, *.tiff)'; ...
             '*.*',          'All Files (*.*)'}, ...
            'Select image to segment');
        if isequal(fname, 0)
            error('No image selected. Exiting.');
        end
        imagePath = fullfile(fdir, fname);
    end
    fprintf('Image selected : %s\n', imagePath);

    %% ── Interactive: select model ───────────────────────────────────
    %
    %   If options.model is not set (or is not a valid built-in/file),
    %   show a list dialogue with all built-in models plus a browse option.
    %
    modelName  = options.model;
    isBuiltin  = ismember(modelName, BUILTIN_MODELS);
    isFilePath = isfile(modelName);

    if ~isBuiltin && ~isFilePath
        % Build the list shown in the dialogue
        browseOption  = 'Browse for custom model...';
        dialogueItems = [BUILTIN_MODELS, {browseOption}];

        % Descriptions shown alongside each option
        descriptions = {
            'cpsam  — Cellpose SAM (default, Cellpose 4)'
            'cyto3  — Cytoplasm model v3'
            'cyto2  — Cytoplasm model v2'
            'cyto   — Cytoplasm model v1'
            'nuclei — Nuclei model'
            browseOption
        };

        fprintf('Select a Cellpose model...\n');
        [selection, confirmed] = listdlg( ...
            'ListString',    descriptions, ...
            'SelectionMode', 'single', ...
            'Name',          'Select Cellpose Model', ...
            'PromptString',  'Choose a built-in model or browse for a custom model:', ...
            'ListSize',      [360 160], ...
            'OKString',      'Select', ...
            'CancelString',  'Cancel');

        if ~confirmed
            error('No model selected. Exiting.');
        end

        chosenItem = dialogueItems{selection};

        if strcmp(chosenItem, browseOption)
            % Open file browser to locate the custom model file
            fprintf('Browse for your custom model file...\n');
            [mname, mdir] = uigetfile( ...
                {'*', 'All Files (*.*)'}, ...
                'Select custom Cellpose model file');
            if isequal(mname, 0)
                error('No custom model file selected. Exiting.');
            end
            modelName = fullfile(mdir, mname);
            fprintf('Custom model selected : %s\n', modelName);
        else
            % User picked a built-in from the list
            modelName = chosenItem;   % e.g. 'cpsam'
            fprintf('Model selected : %s\n', modelName);
        end
    end

    % Resolve model label for display and table column
    if isfile(modelName)
        [~, modelLabel] = fileparts(modelName);
    else
        modelLabel = modelName;
    end

    %% ── Interactive: select Python script ───────────────────────────
    if isempty(options.python_script) || ~isfile(options.python_script)
        fprintf('Select run_cpsam.py...\n');
        [pname, pdir] = uigetfile( ...
            {'*.py', 'Python Scripts (*.py)'; ...
             '*.*',  'All Files (*.*)'}, ...
            'Select run_cpsam.py');
        if isequal(pname, 0)
            error('No Python script selected. Exiting.');
        end
        options.python_script = fullfile(pdir, pname);
    end
    fprintf('Python script  : %s\n', options.python_script);

    %% ── Output folder: alongside image if not specified ─────────────
    if isempty(options.output_dir)
        options.output_dir = fileparts(imagePath);
    end
    fprintf('Output folder  : %s\n\n', options.output_dir);

    %% ── Add Python script folder to MATLAB Python path ──────────────
    scriptFolder = fileparts(options.python_script);
    if ~isempty(scriptFolder)
        % cell(py.sys.path()) returns py.str objects; strcmp against a char
        % array is always false, so convert before comparing or the folder
        % is re-inserted on every call.
        existingPaths = cellfun(@char, cell(py.sys.path()), 'UniformOutput', false);
        if ~any(strcmp(existingPaths, scriptFolder))
            insert(py.sys.path(), int32(0), scriptFolder);
        end
    end

    %% ── Print run summary ───────────────────────────────────────────
    fprintf('── Running Cellpose ─────────────────────────────\n');
    fprintf('Image     : %s\n', imagePath);
    fprintf('Model     : %s\n', modelLabel);
    fprintf('Diameter  : %d\n', options.diameter);
    fprintf('Flow thr. : %.2f\n', options.flow_threshold);
    fprintf('Cellprob  : %.2f\n', options.cellprob);
    fprintf('Output    : %s\n',   options.output_dir);
    fprintf('─────────────────────────────────────────────────\n');

    %% ── Call Python ─────────────────────────────────────────────────
    % Import and immediately reload the module so that any updates to
    % run_cpsam.py on disk take effect without needing to restart MATLAB.
    py.importlib.invalidate_caches();
    try
        cpsam = py.importlib.import_module('run_cpsam');
        cpsam = py.importlib.reload(cpsam);
    catch
        % A stale entry in sys.modules makes reload fail with
        % "spec not found for the module 'run_cpsam'". Remove it and
        % import cleanly from the folder just added to sys.path.
        try
            py.sys.modules.pop('run_cpsam', py.None);
        catch
        end
        py.importlib.invalidate_caches();
        cpsam = py.importlib.import_module('run_cpsam');
    end

    if isempty(options.output_basename)
        pyBaseName = py.None;
    else
        pyBaseName = options.output_basename;
    end

    pyOut = cpsam.run_cpsam( ...
        imagePath,              ...
        options.diameter,       ...
        options.flow_threshold, ...
        options.cellprob,       ...
        options.use_gpu,        ...
        modelName,              ...
        options.output_dir,     ...
        pyBaseName              ...
    );

    maskPath = char(pyOut{1});
    csvPath  = char(pyOut{2});

    fprintf('Seg file saved to     : %s\n', maskPath);
    fprintf('Measurements saved to : %s\n', csvPath);

    %% ── Read measurements CSV ───────────────────────────────────────
    fprintf('Loading measurements...\n');
    results = readtable(csvPath);
    results.Model = repmat({modelLabel}, height(results), 1);

    %% ── Summary ─────────────────────────────────────────────────────
    fprintf('\n── Results Summary ──────────────────────────────\n');
    fprintf('Model             : %s\n', modelLabel);
    fprintf('Total cells       : %d\n', height(results));
    fprintf('Mean area         : %.1f px²\n', mean(results.Area));
    fprintf('Mean eccentricity : %.3f\n',     mean(results.Eccentricity));
    fprintf('Output folder     : %s\n',        options.output_dir);
    fprintf('─────────────────────────────────────────────────\n\n');
    disp(head(results, 5));
end
