function [R, EEG] = ieeglab_recording(EEG)
% ieeglab_recording() - Which recording a dataset comes from, and its folders.
%
% Usage:
%   R = ieeglab_recording(EEG)
%   [R, EEG] = ieeglab_recording(EEG)     % and keep it in EEG.ieeglab.recording
%
% EEGLAB empties EEG.filename and EEG.filepath of every dataset kept as a new
% one (eeg_store), the default of its "Dataset info" window. What iEEGLAB finds
% next to the recording (surfaces, sidecar files, line frequency) and the names
% of the exported files must not depend on them alone, so the recording is also
% read from, in this order:
%   EEG.BIDS.sourcefile        set by ieeglab_import and EEGLAB's BIDS import
%   EEG.ieeglab.recording      kept by ieeglab_import, ieeglab_load,
%                              ieeglab_preprocess, pop_ieeglab_reref and
%                              pop_ieeglab_surfaces
%   EEG.ieeglab.opt.*_tsv      the sidecar files that were loaded
%
% Output:
%   R.file      full path of the recording, or of the .set file it was opened
%               from ('' when not known)
%   R.name      its name without extension and _ieeg/_eeg suffix, e.g.
%               sub-02_ses-ieeg01_task-ccep_run-01 ('' when not known)
%   R.setname   EEG.setname when the recording was opened: a dataset with
%               another name was renamed since
%   R.label     participant label, without 'sub-', from EEG.subject or the BIDS
%               name ('' when neither gives one)
%   R.subject   what tells this participant from others: the label, else the name
%               of the recording ('' when not known)
%   R.merged    true when the dataset holds more than this recording (Edit >
%               Merge datasets), whose events then do not describe it
%   R.folders   cell of the folders to search, the dataset's own first; never
%               empty strings, which would mean MATLAB's current folder
%   R.id        nine characters that tell this recording from others, without
%               naming its folder (a letter first: no table reads them as a
%               number). Made from the full path of R.file and a sample of its
%               bytes or, when the dataset gives no path (file not known, or named
%               without its folder), the file is gone or the dataset is a merge,
%               from the data alone ('' without data)
%
% The path alone would not do: one file (temp.set) can be saved over by the next
% participant. A dataset that iEEGLAB sees for the first time after EEGLAB kept it
% as new (a .set file filtered in EEGLAB first, say), or that one of EEGLAB's own
% importers read (EDF), has no file: only R.id tells it from others, made from its
% channel names, sampling rate, length and values at 16 times. R.id is made when
% one of the functions above first sees the dataset, and kept until other data are
% merged into it, so what iEEGLAB does next does not change it.
%
% Where R.id is wrong:
%   one recording, two identities   without a file, processed differently before
%                                   iEEGLAB first saw it; moved to another folder or
%                                   saved in a file since; opened by its full path
%                                   and then without it; epochs cut again into more,
%                                   overlapping epochs; boundary events without a
%                                   duration that the recording does not have (added
%                                   by hand, say), taken for a merge. Its exports
%                                   then get a _2
%   two recordings, one identity    another participant's data put by a script in a
%                                   dataset iEEGLAB has already seen; a file saved
%                                   over by the next participant while the dataset of
%                                   the one before is open and iEEGLAB has not seen
%                                   it; epoched runs merged and renamed after their
%                                   EEG.urevent was emptied. Make a new dataset, and
%                                   a file, for each participant
%
% Cedric Cannard, iEEGLAB, 2026

isFull = @(f) ~isempty(regexp(f, '^([A-Za-z]:)?[\\/]', 'once'));       % of any system: datasets move
[own, given] = local_own_file(EEG);
source = '';
if isfield(EEG,'BIDS') && isstruct(EEG.BIDS) && isfield(EEG.BIDS,'sourcefile'), source = local_text(EEG.BIDS.sourcefile); end
none = struct('file', '', 'setname', '', 'seconds', NaN, 'trials', 1, 'joins', NaN, 'id', '', 'merged', false);
kept = none;
opt  = struct();
if isfield(EEG,'ieeglab') && isstruct(EEG.ieeglab)
    if isfield(EEG.ieeglab,'recording') && isstruct(EEG.ieeglab.recording) && all(isfield(EEG.ieeglab.recording, {'file','setname'}))
        for f = intersect(fieldnames(none), fieldnames(EEG.ieeglab.recording))'
            if ~isempty(EEG.ieeglab.recording.(f{1})), kept.(f{1}) = EEG.ieeglab.recording.(f{1}); end
        end
    end
    if isfield(EEG.ieeglab,'opt') && isstruct(EEG.ieeglab.opt), opt = EEG.ieeglab.opt; end
end

if isempty(kept.file) && (isFull(source) || isFull(given)), kept = none; end      % saved in a file since: that file tells

R = struct('file', '', 'name', '', 'setname', '', 'label', '', 'subject', '', 'merged', false, 'folders', {{}}, 'id', '');
if ~isempty(source)
    R.file = source; R.setname = local_stem(source);      % the name ieeglab_import gives
    given = source;
elseif ~isempty(kept.file)
    R.file = kept.file; R.setname = kept.setname;
    given = kept.file;
elseif ~isempty(own)
    R.file = own;
    if isfield(EEG,'setname'), R.setname = local_text(EEG.setname); end
end
R.name = local_stem(R.file);

% ---------- folders ----------
folders = {};
if isfield(EEG,'filepath'), folders{end+1} = local_text(EEG.filepath); end
folders = [folders {fileparts(own), fileparts(source), fileparts(kept.file)}];
for f = {'elec_tsv','events_tsv','channels_tsv'}
    if ~isfield(opt, f{1}), continue; end
    t = local_text(opt.(f{1}));
    folders{end+1} = fileparts(t); %#ok<AGROW>
    [~, n] = fileparts(t);
    if isempty(R.name) && ~strcmp(f{1}, 'elec_tsv') && startsWith(n, 'sub-')   % one per run, electrodes one per session
        R.name = regexprep(n, '_(events|channels)$', '');
    end
end
folders = regexprep(folders, '(?<=[^\\/:])[\\/]+$', '');
folders = folders(~cellfun(@isempty, folders));
R.folders = reshape(unique(folders, 'stable'), 1, []);

% ---------- participant ----------
s = '';
if isfield(EEG,'subject'), s = local_text(EEG.subject); end
if isempty(s) && isfield(EEG,'filename') && startsWith(local_text(EEG.filename), 'sub-'), s = local_text(EEG.filename); end
if isempty(s) && startsWith(R.name, 'sub-'), s = R.name; end
tok = regexp(s, '^sub-([A-Za-z0-9]+)', 'tokens', 'once');
if ~isempty(tok), s = tok{1}; end
R.label = s;
% Without a label, the recording's name: the same before and after EEGLAB empties the file name
if isempty(s), s = R.name; end
R.subject = s;

% ---------- merged ----------
seconds = NaN; trials = 1;
if isfield(EEG,'trials') && ~isempty(EEG.trials), trials = max(1, EEG.trials); end
if all(isfield(EEG, {'pnts','trials','srate'})) && ~isempty(EEG.pnts) && ~isempty(EEG.srate) && EEG.srate > 0
    seconds = EEG.pnts * trials / EEG.srate;
end
% Longer than when it was recorded: other data were added, whatever its name. The
% resampler rounds every stretch between breaks up, by less than a sample each time.
% Epochs can overlap, so they are compared with epochs only, and must be more numerous
slack = 0.1;
if trials == 1 && isfield(EEG,'event') && ~isempty(EEG.event)
    slack = slack + 2 * numel(eeg_findboundaries(EEG.event)) / EEG.srate;
end
grown = seconds > kept.seconds + slack && (trials == 1 || (kept.trials > 1 && trials > kept.trials));
named = isfield(EEG,'setname') && contains(local_text(EEG.setname), 'Merged datasets');     % EEGLAB's name for it
% Cut or epoched before the merge, it can be as short as the recording was, and
% renamed since: EEGLAB marks where it joined the two
joins = local_joins(EEG);
ends = 0;
if trials == 1, ends = kept.trials - 1; end               % eeg_epoch2continuous puts one between the epochs
joined = joins > kept.joins + ends;
R.merged = grown || joined || named || kept.merged;

% ---------- identity ----------
% Runs 1 and 2 merged are not runs 1 and 3 merged, though both keep the record of
% run 1. And data.set, or ieeg/data.set, is a file of every participant: own is that
% name taken from MATLAB's current folder, which can be another participant's
added = grown || joined || (named && ~kept.merged);
if ~isempty(kept.id) && ~added
    R.id = kept.id;
elseif isFull(given) && ~added
    f = strrep(R.file, '\', '/');
    if ispc, f = lower(f); end
    R.id = ['r' ieeglab_hash([f '|' local_contents(EEG, R.file)])];
else
    R.id = local_fingerprint(EEG);
end

if nargout > 1 && ~isempty([R.file R.id])                 % the length each time: the next merge is told from it
    if ~isfield(EEG,'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
    EEG.ieeglab.recording = struct('file', R.file, 'setname', R.setname, 'seconds', seconds, 'trials', trials, ...
        'joins', joins, 'id', R.id, 'merged', R.merged);
end
end

function s = local_contents(EEG, file)
% What the file holds: its size and 64 stretches of its bytes, and those of the data
% file beside a header. The same whatever part of it was read, and whatever was done
% with the data since. After the first 128 bytes, the date in a .set file
s = '';
[p, n, e] = fileparts(file);
f = {file};
if strcmpi(e, '.set'), f{2} = fullfile(p, [n '.fdt']);
elseif strcmpi(e, '.vhdr'), f(2:3) = {fullfile(p, [n '.eeg']), fullfile(p, [n '.dat'])};
end
for k = 1:numel(f)
    fid = -1;
    if isfile(f{k}), fid = fopen(f{k}, 'r'); end
    if fid < 0, continue; end
    fseek(fid, 0, 'eof'); b = ftell(fid);
    s = [s sprintf('|%d|', b)]; %#ok<AGROW>
    for at = unique(round(linspace(min(128, b), max(b - 64, 0), 64)))
        fseek(fid, at, 'bof'); s = [s char(fread(fid, [1 64], 'uint8=>uint8'))]; %#ok<AGROW>
    end
    fclose(fid);
end
if isempty(s) && isfolder(file)                            % MEF3: the names and sizes of its files
    d = dir(fullfile(file, '**', '*')); d = d(~[d.isdir]);
    [names, o] = sort({d.name});
    s = [strjoin(names, '|') sprintf('|%d', d(o).bytes)];
end
% Merged before iEEGLAB first saw it: the file is the first run's only. ieeglab_import
% sees every recording it reads: the joins are then the recording's own breaks
imported = isfield(EEG,'etc') && isfield(EEG.etc,'ieeglab_import');
if isempty(s) || (~imported && local_joins(EEG) > 0), s = local_fingerprint(EEG); end
end

function n = local_joins(EEG)
% Boundary events of no known duration, which EEGLAB puts between merged datasets
% (those of a cut have its duration), in the events or, once epoched, in the
% original events. Those of events.tsv (tsv_row) are not of EEGLAB, and one on the
% first sample (New Segment of a BrainVision file) joins nothing
n = 0;
for f = {'event', 'urevent'}
    if ~isfield(EEG, f{1}) || ~isstruct(EEG.(f{1})) || ~isfield(EEG.(f{1}), 'type'), continue; end
    b = EEG.(f{1})(eeg_findboundaries(EEG.(f{1})));
    known = @(v) isnumeric(v) && isscalar(v) && isfinite(v);
    k = true(1, numel(b));
    if isfield(b, 'latency'), k = ~cellfun(@(v) isnumeric(v) && isscalar(v) && v < 2, {b.latency}); end
    for g = intersect({'duration', 'tsv_row'}, fieldnames(b))', k = k & ~cellfun(known, {b.(g{1})}); end
    n = max(n, nnz(k));
end
end

function id = local_fingerprint(EEG)
% Montages are often named alike, so the data count too: every channel, as one
% flat channel is the same in everybody
id = '';
if ~isfield(EEG,'data') || isempty(EEG.data) || ischar(EEG.data), return; end
n = size(EEG.data, 2) * size(EEG.data, 3);
x = single(full(EEG.data(:, unique(round(linspace(1, n, 16))))));
if ~isreal(x), x = [real(x) imag(x)]; end
labels = {}; srate = NaN;
if isfield(EEG,'chanlocs') && isfield(EEG.chanlocs,'labels'), labels = cellfun(@local_text, {EEG.chanlocs.labels}, 'UniformOutput', false); end
if isfield(EEG,'srate') && ~isempty(EEG.srate), srate = EEG.srate; end
id = ['r' ieeglab_hash([strjoin(labels, '|') sprintf('|%.10g', srate, size(EEG.data)) char(typecast(x(:)', 'uint8'))])];
end

function [f, given] = local_own_file(EEG)
% The dataset's own file, as a full path ('' when it was not opened from a file),
% and as the dataset gives it
f = ''; given = '';
if ~isfield(EEG,'filename') || isempty(local_text(EEG.filename)), return; end
f = local_text(EEG.filename);
if isfield(EEG,'filepath'), f = fullfile(local_text(EEG.filepath), f); end
given = f;
if isfile(f), f = ieeglab_abspath(f); end        % exist would also search the MATLAB path
end

function s = local_stem(f)
s = regexprep(regexprep(f, '[\\/]+$', ''), '^.*[\\/]', '');      % either separator: datasets move between systems
[~, s] = fileparts(s);
s = regexprep(s, '_(ieeg|eeg)$', '');
end

function s = local_text(v)
s = '';
if ischar(v) || (isstring(v) && isscalar(v) && ~ismissing(v)), s = strtrim(char(v)); end
if isnumeric(v) && isscalar(v), s = char(string(v)); end      % EEG.subject can be a number
end
