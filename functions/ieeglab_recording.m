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
%   EEG.ieeglab.recording      kept by ieeglab_load, ieeglab_preprocess and
%                              pop_ieeglab_surfaces while the file is known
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
%
% A dataset that iEEGLAB sees for the first time after EEGLAB kept it as new
% (a .set file filtered in EEGLAB first, say) has lost its file: all are empty.
%
% Cedric Cannard, iEEGLAB, 2026

own    = local_own_file(EEG);
source = '';
if isfield(EEG,'BIDS') && isstruct(EEG.BIDS) && isfield(EEG.BIDS,'sourcefile'), source = local_text(EEG.BIDS.sourcefile); end
kept = struct('file', '', 'setname', '');
opt  = struct();
if isfield(EEG,'ieeglab') && isstruct(EEG.ieeglab)
    if isfield(EEG.ieeglab,'recording') && isstruct(EEG.ieeglab.recording) && all(isfield(EEG.ieeglab.recording, {'file','setname'}))
        kept = EEG.ieeglab.recording;
    end
    if isfield(EEG.ieeglab,'opt') && isstruct(EEG.ieeglab.opt), opt = EEG.ieeglab.opt; end
end

R = struct('file', '', 'name', '', 'setname', '', 'label', '', 'subject', '', 'merged', false, 'folders', {{}});
if ~isempty(source)
    R.file = source; R.setname = local_stem(source);      % the name ieeglab_import gives
elseif ~isempty(kept.file)
    R.file = kept.file; R.setname = kept.setname;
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
seconds = NaN;
if all(isfield(EEG, {'pnts','trials','srate'})) && ~isempty(EEG.pnts) && ~isempty(EEG.srate) && EEG.srate > 0
    seconds = EEG.pnts * max(1, EEG.trials) / EEG.srate;
end
R.merged = isfield(EEG,'setname') && contains(local_text(EEG.setname), 'Merged datasets');    % EEGLAB's name for it
if isfield(kept, 'seconds') && isfield(EEG,'trials') && isequal(EEG.trials, 1) && seconds > kept.seconds + 0.1
    R.merged = true;                                      % longer than its recording, whatever its name
end

if nargout > 1 && ~isempty(R.file) && isempty(kept.file)
    if ~isfield(EEG,'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
    EEG.ieeglab.recording = struct('file', R.file, 'setname', R.setname, 'seconds', seconds);
end
end

function f = local_own_file(EEG)
% The dataset's own file, as a full path ('' when it was not opened from a file)
f = '';
if ~isfield(EEG,'filename') || isempty(local_text(EEG.filename)), return; end
f = local_text(EEG.filename);
if isfield(EEG,'filepath'), f = fullfile(local_text(EEG.filepath), f); end
if exist(f, 'file') == 2, f = ieeglab_abspath(f); end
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
