function [files, com] = ieeglab_export(EEG, outdir, opt)
% ieeglab_export() - Save iEEGLAB results as plain files anyone can open.
%
% Usage:
%   files = ieeglab_export(EEG)              % asks for a folder
%   files = ieeglab_export(EEG, outdir)
%   files = ieeglab_export(EEG, outdir, opt)
%
% Writes, for whatever results exist on the dataset:
%   <prefix>_desc-channels_ieeglab.tsv       one row per contact: label, x, y, z,
%                                            status, status_description,
%                                            clinical_zone, in_degree, n_sites_tested,
%                                            recording_id (see .prefix)
%   <prefix>_desc-n1_ieeglab.tsv             N1 results, one row per site x contact
%                                            (every tested pair, with p_adj / significant)
%   <prefix>_desc-crp_ieeglab.tsv            CRP results, one row per site x contact
%   <prefix>_desc-ccepresponse_ieeglab.tsv   connectivity matrix, rows = stimulation
%                                            sites, columns = contacts: 1 response,
%                                            0 tested without response, n/a not tested
%   <prefix>_desc-ccepamplitude_ieeglab.tsv  N1 amplitude / latency (or CRP tau_R /
%   <prefix>_desc-cceplatency_ieeglab.tsv    explained variance) of the SIGNIFICANT
%                                            responses; n/a elsewhere. The values of
%                                            every tested pair are in the n1/crp TSV.
%   <prefix>_desc-contrastcontacts_ieeglab.tsv  condition contrast (ieeglab_contrast):
%   <prefix>_desc-contrastclusters_ieeglab.tsv  one row per contact, one per cluster
%   <prefix>_desc-pipeline_ieeglab.json      provenance: every option used, plugin
%                                            version, reference, bad channels
%   <prefix>_ieeglab.mat                     all of the above as MATLAB variables
%
% Tables are tab-separated with a header row, and missing values are written
% as n/a - the BIDS derivatives convention - so they open directly in Excel,
% R, pandas or MATLAB. A connectivity matrix that no longer matches the N1/CRP
% results next to it (they were recomputed after it was built) is not
% exported; a warning says so.
%
% Options:
%   .formats    cellstr, any of {'tsv','json','mat'}. Default all three.
%   .prefix     filename stem. Default: the name of the dataset's file, with its
%               participant (sub-02_clean); for a dataset not saved yet, the name
%               of its recording, e.g. sub-02_ses-01_task-ccep_run-01 (see
%               ieeglab_recording), followed by the name you gave the dataset
%               (EEG.setname) if you renamed it. Files of that name already in
%               the folder are replaced only when they come from the same
%               recording. When they come from another, or do not say, _2 (_3,
%               ...) is added and a message says so. The json, the mat and the
%               channels tsv say it (recording_id); files written by iEEGLAB
%               1.3.1 or older do not. See ieeglab_recording for how a recording
%               is told from others, also when its file is not known. With a
%               prefix you give, files of that name are replaced, whatever
%               recording they come from.
%   .overwrite  default true: files replaced are listed. When false, an export
%               whose files are already there is refused; every target is checked
%               before anything is written, so the folder is left untouched.
%               Files that are kept (see .prefix) are not targets: next to files
%               of an older iEEGLAB, the first export writes _2, and only the
%               next one is refused.
%   .verbose    default true
%
% Cedric Cannard, iEEGLAB, 2026

files = {};
com = '';
ieeglab_require_data(EEG, 'ieeglab_export');
if nargin < 3 || isempty(opt), opt = struct(); end
def = struct('formats', {{'tsv','json','mat'}}, 'prefix', '', 'overwrite', true, 'verbose', true);
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(opt,f{i}) || isempty(opt.(f{i})), opt.(f{i}) = def.(f{i}); end
end
opt.formats = cellstr(string(opt.formats));
fmt = lower(strtrim(opt.formats));
unknown = setdiff(fmt, {'tsv','json','mat'});
if ~isempty(unknown)
    error('ieeglab_export:badFormat', 'Unknown format(s): %s. Use tsv, json and/or mat.', strjoin(unknown, ', '));
end

if nargin < 2 || isempty(outdir)
    start = pwd;
    rec = ieeglab_recording(EEG);
    if ~isempty(rec.folders) && isfolder(rec.folders{1}), start = rec.folders{1}; end
    outdir = uigetdir(start, 'Choose a folder for the iEEGLAB results');
    if isequal(outdir, 0), return; end
end
outdir = char(outdir);

rec = ieeglab_recording(EEG);
prefix = char(opt.prefix); note = '';
if isempty(prefix)
    asked = local_prefix(EEG, rec); prefix = asked; k = 1;
    [others, why] = local_is_others(rec.id, outdir, prefix);
    while others
        k = k + 1; prefix = sprintf('%s_%d', asked, k);
        others = local_is_others(rec.id, outdir, prefix);
    end
    if k > 1
        note = sprintf(['[export] The files %s_* in %s %s. They are kept, and this export is written as %s_*. ' ...
            'To replace them, delete them first or set opt.prefix = ''%s''.\n'], asked, outdir, why, prefix, asked);
    end
end
fn = @(desc, ext) fullfile(outdir, sprintf('%s_desc-%s_ieeglab.%s', prefix, desc, ext));

% ---------- collect ----------
EEG = ieeglab_check_results(EEG);            % results of other data are not exported, with a warning
R = struct();
haveM = isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'ccep_matrix') && ~isempty(EEG.ieeglab.ccep_matrix);
if haveM
    [ok, why] = ieeglab_matrix_current(EEG);
    if ~ok
        warning('ieeglab_export:staleMatrix', 'The connectivity matrix is not exported: %s.', why);
        haveM = false;
    end
end
R.channels = local_channel_table(EEG, haveM, rec.id);
if isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'n1') && isfield(EEG.ieeglab.n1,'table') && ~isempty(EEG.ieeglab.n1.table)
    R.n1 = EEG.ieeglab.n1.table;
end
if isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'stats') && isfield(EEG.ieeglab.stats,'table') && ~isempty(EEG.ieeglab.stats.table)
    R.crp = EEG.ieeglab.stats.table;
end
if haveM
    R.ccep_matrix = EEG.ieeglab.ccep_matrix;
end
if isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'contrast') && isstruct(EEG.ieeglab.contrast) && isfield(EEG.ieeglab.contrast,'contacts')
    R.contrast_contacts = EEG.ieeglab.contrast.contacts;
    R.contrast_clusters = EEG.ieeglab.contrast.clusters;
end
R.pipeline = local_provenance(EEG, haveM, rec);

% ---------- plan every file first ----------
plan = struct('file', {}, 'kind', {}, 'data', {});
if any(strcmp(fmt,'tsv'))
    plan(end+1) = struct('file', fn('channels','tsv'), 'kind', 'table', 'data', {R.channels});
    if isfield(R,'n1'),  plan(end+1) = struct('file', fn('n1','tsv'),  'kind', 'table', 'data', {R.n1}); end
    if isfield(R,'crp'), plan(end+1) = struct('file', fn('crp','tsv'), 'kind', 'table', 'data', {R.crp}); end
    if isfield(R,'contrast_contacts')
        plan(end+1) = struct('file', fn('contrastcontacts','tsv'), 'kind', 'table', 'data', {R.contrast_contacts});
        plan(end+1) = struct('file', fn('contrastclusters','tsv'), 'kind', 'table', 'data', {R.contrast_clusters});
    end
    if haveM
        M = R.ccep_matrix;
        descs = struct('response','ccepresponse', 'amplitude_uv','ccepamplitude', 'latency_ms','cceplatency', ...
                       'tR_ms','cceptr', 'explained_var','ccepexplainedvar');
        for m = fieldnames(descs)'
            if ~isfield(M, m{1}), continue; end
            A = M.(m{1});
            if ~strcmp(m{1}, 'response'), A(M.response ~= 1) = NaN; end   % significant responses only
            plan(end+1) = struct('file', fn(descs.(m{1}),'tsv'), 'kind', 'matrix', ...
                'data', {struct('A', A, 'rows', {M.sites}, 'cols', {M.channels})}); %#ok<AGROW>
        end
    end
end
if any(strcmp(fmt,'json'))
    plan(end+1) = struct('file', fn('pipeline','json'), 'kind', 'json', 'data', {R.pipeline});
end
if any(strcmp(fmt,'mat'))
    plan(end+1) = struct('file', fullfile(outdir, sprintf('%s_ieeglab.mat', prefix)), 'kind', 'mat', 'data', {R});
end

exists = arrayfun(@(p) isfile(p.file), plan);
if ~opt.overwrite
    if any(exists)
        [~, n, e] = cellfun(@fileparts, {plan(exists).file}, 'UniformOutput', false);
        error('ieeglab_export:exists', ...
            'overwrite is false and %d target file(s) already exist in %s (nothing was written): %s', ...
            nnz(exists), outdir, strjoin(strcat(n, e), ', '));
    end
end
if ~isfolder(outdir)
    [ok, msg] = mkdir(outdir);
    if ~ok, error('ieeglab_export:mkdir', 'Cannot create %s: %s', outdir, msg); end
end

% ---------- write ----------
fprintf('%s', note);
for k = 1:numel(plan)
    switch plan(k).kind
        case 'table',  local_write_table(plan(k).data, plan(k).file);
        case 'matrix', local_write_matrix(plan(k).data, plan(k).file);
        case 'json',   local_write_json(plan(k).data, plan(k).file);
        case 'mat',    S = plan(k).data; save(plan(k).file, '-struct', 'S', '-v7');
    end
    files{end+1} = plan(k).file; %#ok<AGROW>
end

if opt.verbose
    fprintf('[export] Wrote %d file(s) to %s\n', numel(files), outdir);
    for i = 1:numel(files)
        [~, n, e] = fileparts(files{i}); note = '';
        if exists(i), note = '   (replaced the file of that name)'; end
        fprintf('           %s%s%s\n', n, e, note);
    end
end
com = sprintf('ieeglab_export(EEG, ''%s'', %s);', strrep(outdir, '''', ''''''), ...
    ieeglab_literal(opt, {'verbose'}));
end

% ======================= helpers =======================

function p = local_prefix(EEG, R)
% The dataset's name, with enough of its recording's to tell it from the others
clean = @(s) regexprep(s, '[^\w-]', '_');
rec = clean(R.name);
who = rec;                                     % participant, else recording
if ~isempty(R.label), who = ['sub-' clean(R.label)]; end
has = @(s, w) isempty(w) || ~isempty(regexpi(s, [regexptranslate('escape', w) '(?![A-Za-z0-9])'], 'once'));

p = '';
if isfield(EEG,'filename') && ~isempty(EEG.filename)         % saved by the user
    [~, p] = fileparts(EEG.filename);
    p = regexprep(p, '_(ieeg|eeg)$', '');
    if ~has(p, who), p = [who '_' p]; end
end
if isempty(p)                                  % not saved: EEGLAB empties the file name of a new dataset
    name = '';
    if isfield(EEG,'setname'), name = strtrim(char(EEG.setname)); end
    given = regexprep(name, '( epochs)+$', '');   % added by ieeglab_preprocess
    first = regexprep(R.setname, '( epochs)+$', '');
    if ~isempty(rec) && any(strcmp(given, {'', 'iEEGLAB', R.name, first}))
        p = rec;                                  % never renamed
    elseif ~isempty(rec) && ~isempty(first) && ~isempty(regexp(name, ['^' regexptranslate('escape', first) '(?![A-Za-z0-9])'], 'once'))
        p = [rec clean(name(numel(first)+1:end))];   % EEGLAB added to the name (raw resampled)
    elseif ~isempty(name)
        p = clean(name);                          % a name given by the user, or a merge
        lead = rec; if R.merged || isempty(rec), lead = who; end
        if ~has(p, who), p = [lead '_' p]; end
    end
end
if isempty(p), p = 'ieeglab'; end
end

function [tf, why] = local_is_others(mine, outdir, prefix)
% Could the files of that name in the folder come from another recording than
% this one? Yes unless each file that can say it (json, mat, channels tsv) names
% this one: an extra set of files is better than a lost one.
base = fullfile(outdir, prefix);
f = {[base '_desc-pipeline_ieeglab.json'], [base '_ieeglab.mat'], [base '_desc-channels_ieeglab.tsv']};
f = f(isfile(f));
id = cellfun(@local_id_in, f, 'UniformOutput', false);
silent = cellfun(@isempty, id);
if isempty(f)
    tf = ~isempty(dir([base '_desc-*_ieeglab.*']));
else
    tf = isempty(mine) || ~all(strcmp(id, mine));
end
if all(silent)
    why = 'do not say which recording they come from';
elseif all(silent | strcmp(id, mine))                   % the tsv of an iEEGLAB that named it in the json and mat only
    why = 'do not all say which recording they come from';
else
    why = 'come from another recording, or from this one in another file or folder, or processed differently before iEEGLAB';
end
end

function id = local_id_in(f)
% The recording a file says it comes from ('' when it does not: written by an
% older iEEGLAB, edited or cut short)
id = '';
try
    if endsWith(f, '.json')
        P = jsondecode(fileread(f)); id = char(P.dataset.recording_id);
    elseif endsWith(f, '.mat')
        P = load(f, 'pipeline'); id = char(P.pipeline.dataset.recording_id);
    else
        fid = fopen(f, 'r'); c = onCleanup(@() fclose(fid));
        head = strsplit(fgetl(fid), '\t', 'CollapseDelimiters', false);
        row  = strsplit(fgetl(fid), '\t', 'CollapseDelimiters', false);
        id = regexprep(row{strcmp(head, 'recording_id')}, '^n/a$', '');
    end
catch
end
end

function T = local_channel_table(EEG, haveM, id)
C = EEG.nbchan;
cl = EEG.chanlocs;
label = strings(C,1); x = nan(C,1); y = nan(C,1); z = nan(C,1);
status = repmat("n/a", C, 1); desc = strings(C,1); zone = strings(C,1);
for i = 1:C
    label(i) = string(cl(i).labels);
    x(i) = local_num(local_field(cl(i),'X')); y(i) = local_num(local_field(cl(i),'Y')); z(i) = local_num(local_field(cl(i),'Z'));
    status(i) = local_text(local_field(cl(i),'status'), "n/a");
    desc(i)   = local_text(local_field(cl(i),'status_description'), "");
    zone(i)   = local_text(local_field(cl(i),'clinical_zone'), "");
end
T = table(label, x, y, z, status, desc, zone, ...
    'VariableNames', {'name','x','y','z','status','status_description','clinical_zone'});
if haveM
    M = EEG.ieeglab.ccep_matrix;
    [tf, loc] = ismember(upper(cellstr(label)), upper(M.channels));
    inDeg = nan(C,1); nTested = nan(C,1);
    inDeg(tf) = M.in_degree(loc(tf));
    nt = sum(~isnan(M.response), 1)';
    nTested(tf) = nt(loc(tf));
    T.in_degree = inDeg;
    T.n_sites_tested = nTested;
end
T.recording_id = repmat(string(id), C, 1);      % a tsv-only export has no other file to say it
end

function v = local_field(s, fld)
if isfield(s, fld), v = s.(fld); else, v = []; end
end

function v = local_num(x)
if isempty(x) || ~isnumeric(x), v = NaN; else, v = double(x(1)); end
end

function s = local_text(x, default)
if isempty(x) || ~(ischar(x) || isstring(x)), s = default; return; end
s = string(x); s = s(1);
if ismissing(s) || strtrim(s) == "", s = default; end
end

function local_write_table(T, f)
fid = fopen(f, 'w');
if fid < 0, error('ieeglab_export:open', 'Cannot write %s', f); end
c = onCleanup(@() fclose(fid));
vn = T.Properties.VariableNames;
fprintf(fid, '%s\n', strjoin(vn, '\t'));
cols = cell(1, numel(vn));
for j = 1:numel(vn), cols{j} = local_col2str(T.(vn{j})); end
for i = 1:height(T)
    row = strings(1, numel(vn));
    for j = 1:numel(vn), row(j) = cols{j}(i); end
    fprintf(fid, '%s\n', strjoin(row, sprintf('\t')));
end
end

function local_write_matrix(D, f)
fid = fopen(f, 'w');
if fid < 0, error('ieeglab_export:open', 'Cannot write %s', f); end
c = onCleanup(@() fclose(fid));
fprintf(fid, 'stimulation_site\t%s\n', strjoin(cellstr(D.cols(:)'), '\t'));
for i = 1:numel(D.rows)
    vals = local_col2str(D.A(i,:)');
    fprintf(fid, '%s\t%s\n', D.rows{i}, strjoin(vals', sprintf('\t')));
end
end

function s = local_col2str(x)
% Column -> string column, BIDS n/a for missing, no embedded tabs/newlines.
n = size(x, 1);
if islogical(x)
    s = strings(n,1); s(x) = "true"; s(~x) = "false";
elseif isnumeric(x)
    x = double(x(:,1));
    s = strings(n,1);
    ok = isfinite(x);
    s(ok) = compose('%.6g', x(ok));
    s(~ok) = "n/a";
else
    s = string(x);
    s = s(:,1);
    s(ismissing(s) | strtrim(s) == "") = "n/a";
    s = regexprep(s, '[\t\r\n]+', ' ');
end
end

function local_write_json(S, f)
try
    txt = jsonencode(S, 'PrettyPrint', true);
catch
    txt = jsonencode(S);
end
fid = fopen(f, 'w');
if fid < 0, error('ieeglab_export:open', 'Cannot write %s', f); end
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', txt);
end

function P = local_provenance(EEG, haveM, rec)
P = struct();
P.generated_by = 'iEEGLAB';
P.ieeglab_version = local_version();
P.date = char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss'));
P.matlab_version = version;
P.dataset = struct('recording', rec.name, 'recording_id', rec.id, 'filename', local_str(EEG, 'filename'), 'setname', local_str(EEG, 'setname'), ...
    'srate', EEG.srate, 'nbchan', EEG.nbchan, 'trials', EEG.trials, 'pnts', EEG.pnts);
if isfield(EEG,'times') && ~isempty(EEG.times), P.dataset.epoch_ms = [EEG.times(1) EEG.times(end)]; end
P.reference = local_str(EEG, 'ref');
if isfield(EEG,'ieeglab')
    I = EEG.ieeglab;
    if isfield(I,'opt'),  P.options = local_sanitize(I.opt, 0); end
    if isfield(I,'car'),  P.rereferencing = local_sanitize(I.car, 0); end
    if isfield(I,'blank'), P.stimulation_blanking = local_sanitize(I.blank, 0); end
    if isfield(I,'removed_channels'), P.removed_channels = I.removed_channels; end
    if isfield(I,'n1') && isfield(I.n1,'opt'), P.n1_options = local_sanitize(I.n1.opt, 0); end
    if isfield(I,'stats') && isfield(I.stats,'opt'), P.crp_options = local_sanitize(I.stats.opt, 0); end
    if haveM
        M = I.ccep_matrix;
        P.ccep_matrix = struct('source', M.source, 'n_sites', numel(M.sites), ...
            'n_channels', numel(M.channels), 'n_tested', M.n_tested, ...
            'n_significant', M.n_significant, 'density', M.density, ...
            'metric_matrices', 'significant responses only; n/a elsewhere');
    end
end
end

function v = local_version()
v = 'unknown';
w = which('eegplugin_ieeglab');
if isempty(w), return; end
t = regexp(fileread(w), 'vers\s*=\s*''([^'']+)''', 'tokens', 'once');
if ~isempty(t), v = t{1}; end
end

function s = local_str(S, f)
s = '';
if isfield(S, f) && ~isempty(S.(f)) && (ischar(S.(f)) || isstring(S.(f))), s = char(S.(f)); end
end

function out = local_sanitize(x, depth)
% Keep what JSON can represent sensibly; summarise the rest.
if depth > 4, out = '<nested>'; return; end
if istable(x)
    out = sprintf('<table %dx%d>', height(x), width(x));
elseif isstruct(x)
    if numel(x) > 1
        out = sprintf('<struct array 1x%d>', numel(x));
        return
    end
    out = struct();
    fns = fieldnames(x);
    for i = 1:numel(fns)
        out.(fns{i}) = local_sanitize(x.(fns{i}), depth + 1);
    end
elseif (isnumeric(x) || islogical(x)) && numel(x) > 64
    out = sprintf('<%s %s>', class(x), mat2str(size(x)));
elseif iscell(x)
    if all(cellfun(@(c) ischar(c) || isstring(c), x(:))) && numel(x) <= 256
        out = cellstr(x(:)');
    else
        out = sprintf('<cell %s>', mat2str(size(x)));
    end
elseif isa(x, 'function_handle')
    out = func2str(x);
else
    out = x;
end
end
