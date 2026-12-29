function com = pop_ieeglab_freesurfer(EEG)
% pop_ieeglab_freesurfer() - Build this participant's pial surfaces from the T1
%                            MRI with FreeSurfer: dialog of ieeglab_freesurfer.
%
% Usage:
%   com = pop_ieeglab_freesurfer(EEG)
%
% For a dataset that shares the T1 but no surfaces. FreeSurfer runs by itself
% for several hours; MATLAB can be closed meanwhile. When its log says DONE,
% iEEGLAB > Choose brain surfaces finds the surfaces.
%
% FreeSurfer must be installed (on Windows, inside WSL) with its free license:
% https://surfer.nmr.mgh.harvard.edu/fswiki/rel7downloads
% The electrode coordinates must be in the space of the T1 given here.
%
% Cedric Cannard, iEEGLAB, 2026

com = '';
ieeglab_require_data(EEG, 'pop_ieeglab_freesurfer');
[t1, outdir] = local_defaults(EEG);
where = 'Empty: found by itself';
if ispc, where = 'Empty: found by itself in WSL. A Linux path, e.g. /usr/local/freesurfer/7.4.1'; end

uilist = { ...
    {'style' 'text' 'string' 'T1 MRI (.nii, .nii.gz or .mgz), in the space of the electrode coordinates'}, ...
    {'style' 'edit' 'string' t1 'tag' 't1' 'horizontalalignment' 'left'}, ...
    {'style' 'pushbutton' 'string' 'Browse...' 'callback' @(s, ~) local_browse(s, 't1', t1)}, ...
    {'style' 'text' 'string' 'Folder for the surfaces (derivatives/freesurfer/sub-<label> of the dataset)'}, ...
    {'style' 'edit' 'string' outdir 'tag' 'outdir' 'horizontalalignment' 'left'}, ...
    {'style' 'pushbutton' 'string' 'Browse...' 'callback' @(s, ~) local_browse(s, 'outdir', outdir)}, ...
    {'style' 'text' 'string' ['FreeSurfer folder. ' where]}, ...
    {'style' 'edit' 'string' '' 'tag' 'fshome' 'horizontalalignment' 'left'}, ...
    {'style' 'text' 'string' 'Processor cores'}, {'style' 'edit' 'string' '4' 'tag' 'threads'}, ...
    {'style' 'text' 'string' ['FreeSurfer has to be installed, with its free license. It takes several hours and goes on by ' ...
        'itself: MATLAB can be closed.']}};
[res, ~, ~, g] = inputgui('geometry', {1 [1 0.2] 1 [1 0.2] 1 1 [1 0.3] 1}, 'uilist', uilist, 'minwidth', 700, ...
    'title', 'iEEGLAB: build brain surfaces (FreeSurfer)', 'helpcom', 'pophelp(''ieeglab_freesurfer'')');
if isempty(res), return; end

args = {'threads', str2double(g.threads)};
if ~isempty(strtrim(g.fshome)), args = [args {'fshome', strtrim(g.fshome)}]; end
[~, com] = ieeglab_freesurfer(strtrim(g.t1), strtrim(g.outdir), args{:});
end

function [t1, outdir] = local_defaults(EEG)
% The participant's T1 in the BIDS dataset (anat folders, then
% derivatives/freesurfer), and where the surfaces go
t1 = ''; outdir = '';
R = ieeglab_recording(EEG);
if isempty(R.folders) || isempty(R.subject), return; end
sub = ['sub-' R.subject];
for k = 1:numel(R.folders)
    at = regexp(R.folders{k}, ['^(.*[\\/])' regexptranslate('escape', sub) '([\\/].*)?$'], 'tokens', 'once');
    if isempty(at), continue; end
    root = regexprep(at{1}, '[\\/]derivatives[\\/].*$', '');
    root = regexprep(root, '[\\/]+$', '');
    outdir = fullfile(root, 'derivatives', 'freesurfer', sub);
    d = [dir(fullfile(root, sub, 'anat', '*T1w*.nii*')); dir(fullfile(root, sub, '*', 'anat', '*T1w*.nii*')); ...
         dir(fullfile(outdir, '*T1w*.nii*'))];
    if ~isempty(d), t1 = fullfile(d(1).folder, d(1).name); end
    return
end
outdir = fullfile(R.folders{1}, 'derivatives', 'freesurfer', sub);
end

function local_browse(src, tag, start)
fig = ancestor(src, 'figure');
if strcmp(tag, 't1')
    [f, p] = uigetfile({'*.nii;*.nii.gz;*.gz;*.mgz', 'T1 MRI (*.nii, *.nii.gz, *.mgz)'}, 'Select the T1 MRI', start);
    if isequal(f, 0), return; end
    v = fullfile(p, f);
else
    v = uigetdir(start, 'Folder for the surfaces');
    if isequal(v, 0), return; end
end
set(findobj(fig, 'tag', tag), 'string', v);
end
