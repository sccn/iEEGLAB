function files = ieeglab_remembered_surfaces(EEG, files)
% ieeglab_remembered_surfaces() - Brain surface files remembered for a dataset.
%
% Usage:
%   files = ieeglab_remembered_surfaces(EEG)      % recall
%   ieeglab_remembered_surfaces(EEG, files)       % remember
%
% Recall returns the surfaces stored on the dataset (EEG.ieeglab.opt.surf_files),
% else the ones last used for the same subject of the same dataset (BIDS root
% folder) in any MATLAB session (MATLAB preference iEEGLAB/surf_files): sub-02 of
% another dataset is another person. Files that no longer exist are dropped.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin > 1
    try
        [subject, root] = local_who(EEG);
        setpref('iEEGLAB', 'surf_files', struct('subject', subject, 'root', root, 'files', {cellstr(files)}));
    catch
    end
    return
end

files = {};
if isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'opt') && isstruct(EEG.ieeglab.opt) && ...
   isfield(EEG.ieeglab.opt,'surf_files') && ~isempty(EEG.ieeglab.opt.surf_files)
    files = cellstr(EEG.ieeglab.opt.surf_files);
else
    try
        last = getpref('iEEGLAB', 'surf_files');
        [subject, root] = local_who(EEG);
        sameRoot = isfield(last, 'root') && strcmpi(char(last.root), root);   % both '' when no folder is known
        known = ~isempty(subject) || ~isempty(root);       % neither known: it could be anyone's
        if known && isequal(last.subject, subject) && sameRoot, files = cellstr(last.files); end
    catch
    end
end
files = files(cellfun(@(f) exist(f,'file') == 2, files));
files = files(:)';
end

function [subject, root] = local_who(EEG)
% The participant, and the dataset's root folder: above sub-<label> (and
% ses-/ieeg folders), or the data folder
R = ieeglab_recording(EEG);
subject = R.subject;
root = '';
if ~isempty(R.folders), root = R.folders{1}; end
p = root;
for k = 1:4
    [up, name] = fileparts(p);
    if isempty(name) || strcmp(up, p), break; end
    if startsWith(name, 'sub-'), root = up; break; end
    p = up;
end
end
