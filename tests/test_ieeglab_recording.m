function tests = test_ieeglab_recording
% test_ieeglab_recording - A dataset keeps track of its recording when EEGLAB
% keeps it as a new dataset (which empties its file name and folder), menu
% entries that only draw add no dataset, and FreeSurfer runs are prepared,
% started and copied as they should.
%
% All headless. FreeSurfer itself is replaced by a small script that writes the
% files recon-all would write.
%
% Cedric Cannard, iEEGLAB, 2026

tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.TestData.root = root;
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
set(0, 'DefaultFigureVisible', 'off');
tc.TestData.old = [];
if ispref('iEEGLAB', 'surf_files'), tc.TestData.old = getpref('iEEGLAB', 'surf_files'); rmpref('iEEGLAB', 'surf_files'); end
tc.TestData.tmp = tempname; mkdir(tc.TestData.tmp);
S = {'seeg', 'sub-02_ses-ieeg01_task-ccep_run-01'; 'ecog', 'sub-ccepAgeUMCU02_ses-1_task-SPESclin_run-041456'};
tc.TestData.names = S(:, 2)';
opt = struct('apply_epoch', true, 'epoch_window', [-500 1000], 'remove_no_coords', true, ...
    'remove_bad_channels', true, 'plot', false, 'verbose', false); %#ok<NASGU>
for k = 1:2                                      % as from the menus: each result is a new dataset
    [~, EEG] = evalc('pop_loadset(''filename'', [S{k,2} ''_ieeg.set''], ''filepath'', fullfile(root, ''tutorial'', S{k,1}))');
    [~, EEG] = evalc('ieeglab_load(EEG, struct(''event_field'', ''electrical_stimulation_site''))');
    tc.TestData.loaded{k} = local_new_dataset(EEG);
    EEG = tc.TestData.loaded{k}; %#ok<NASGU>
    [~, EEG] = evalc('ieeglab_preprocess(EEG, opt)');
    tc.TestData.epoched{k} = local_new_dataset(EEG);
end
end

function teardownOnce(tc)
if isfield(tc.TestData, 'tmp') && isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
if ispref('iEEGLAB', 'surf_files'), rmpref('iEEGLAB', 'surf_files'); end
if isfield(tc.TestData, 'old') && ~isempty(tc.TestData.old), setpref('iEEGLAB', 'surf_files', tc.TestData.old); end
end

function EEG = local_new_dataset(EEG)
% What EEGLAB's "Dataset info" does with its default, Ok
[~, ~, EEG] = evalc('eeg_store([], EEG)');
assert(isempty(EEG.filename) && isempty(EEG.filepath), 'EEGLAB no longer empties the file name of a new dataset.');
end

% ======================= the recording is still known =======================

function test_surfaces_found_after_new_dataset(tc)
[files, info] = ieeglab_brain_surfaces(tc.TestData.loaded{1});
tc.verifyNumElements(files, 2);
tc.verifyEqual(info.kind, 'participant');
[~, E] = evalc('pop_ieeglab_surfaces(tc.TestData.loaded{1}, ''surf_files'', {''pial.L.surf.gii'', ''pial.R.surf.gii''})');
tc.verifyEqual(E.ieeglab.opt.surf_files, fullfile(tc.TestData.root, 'tutorial', 'seeg', {'pial.L.surf.gii', 'pial.R.surf.gii'}));
end

function test_surfaces_are_not_offered_to_another_participant(tc)
% Two datasets without file name, folder or subject used to be taken for the same participant
files = fullfile(tc.TestData.root, 'tutorial', 'seeg', {'pial.L.surf.gii', 'pial.R.surf.gii'});
ieeglab_remembered_surfaces(tc.TestData.loaded{1}, files);
tc.verifyEqual(ieeglab_remembered_surfaces(tc.TestData.loaded{1}), files);
tc.verifyEmpty(ieeglab_remembered_surfaces(tc.TestData.loaded{2}));
A = struct('subject', '', 'filename', '', 'filepath', '');
ieeglab_remembered_surfaces(A, files);
tc.verifyEmpty(ieeglab_remembered_surfaces(A), 'Nothing known of the dataset: it could be anyone''s.');
end

function test_sidecars_found_after_new_dataset(tc)
for k = 1:2
    for s = {'electrodes', 'events', 'channels'}
        tc.verifyNotEmpty(ieeglab_bids_sibling(tc.TestData.loaded{k}, s{1}), s{1});
    end
end
end

function test_unknown_recording_gives_no_folder(tc)
% An empty folder would search MATLAB's current folder: another recording's files
E = struct('filepath', '', 'filename', '', 'setname', 'x', 'subject', '');
R = ieeglab_recording(E);
tc.verifyEmpty(R.folders); tc.verifyEmpty(R.file); tc.verifyEmpty(R.name);
here = cd(fullfile(tc.TestData.root, 'tutorial', 'seeg')); c = onCleanup(@() cd(here));
E.chanlocs = struct('labels', {'A1'}, 'X', {1}, 'Y', {1}, 'Z', {1});
files = ieeglab_brain_surfaces(E, 'check_fit', false);
tc.verifyFalse(any(contains(files, fullfile('tutorial', 'seeg'))));
end

function test_import_with_relative_path_survives_cd(tc)
here = cd(fullfile(tc.TestData.root, 'tutorial')); c = onCleanup(@() cd(here));
[~, EEG] = evalc('ieeglab_import(fullfile(''seeg'', [tc.TestData.names{1} ''_ieeg.set'']))');
cd(tc.TestData.tmp);
tc.verifyNotEmpty(ieeglab_bids_sibling(EEG, 'events'));
tc.verifyTrue(isfile(EEG.BIDS.sourcefile));
end

% ======================= export names =======================

function test_exports_of_two_participants_stay_apart(tc)
d = fullfile(tc.TestData.tmp, 'both');
for k = 1:2
    f = ieeglab_export(tc.TestData.epoched{k}, d, struct('verbose', false));
    [~, n] = cellfun(@fileparts, f, 'UniformOutput', false);
    tc.verifyTrue(all(startsWith(n, [tc.TestData.names{k} '_'])), strjoin(n, ', '));
end
tc.verifyNumElements(dir(fullfile(d, 'sub-*')), 6);
j = jsondecode(fileread(fullfile(d, [tc.TestData.names{1} '_desc-pipeline_ieeglab.json'])));
tc.verifyEqual(j.dataset.recording, tc.TestData.names{1});
end

function test_export_name_of_renamed_and_merged_datasets(tc)
o = struct('formats', {{'json'}}, 'verbose', false);
rec = tc.TestData.names{1};
E = tc.TestData.epoched{1}; E.setname = 'after CARLA';
tc.verifyEqual(local_exported(tc, E, o), [rec '_after_CARLA_desc-pipeline_ieeglab.json'], 'Runs stay apart.');
E.setname = [rec ' resampled'];
tc.verifyEqual(local_exported(tc, E, o), [rec '_resampled_desc-pipeline_ieeglab.json']);
E.setname = 'sub-02 CARLA';
tc.verifyEqual(local_exported(tc, E, o), 'sub-02_CARLA_desc-pipeline_ieeglab.json');
[~, M] = evalc('pop_mergeset(tc.TestData.epoched{1}, tc.TestData.epoched{1})');
tc.verifyEqual(local_exported(tc, M, o), 'sub-02_Merged_datasets_desc-pipeline_ieeglab.json', 'Not the name of the first run.');
E.filename = 'mine.set';
tc.verifyEqual(local_exported(tc, E, o), 'sub-02_mine_desc-pipeline_ieeglab.json', 'A saved dataset: its file''s name, with the participant.');
% imported, never saved, epoched by iEEGLAB
E = tc.TestData.epoched{1}; E.ieeglab = rmfield(E.ieeglab, 'recording'); E.ieeglab.opt = struct();
E.BIDS.sourcefile = fullfile('x', 'sub-07_task-rest_run-02_ieeg.mefd'); E.setname = 'sub-07_task-rest_run-02 epochs';
tc.verifyEqual(local_exported(tc, E, o), 'sub-07_task-rest_run-02_desc-pipeline_ieeglab.json');
E = rmfield(E, 'BIDS'); E.setname = 'my data'; E.subject = '';
tc.verifyEqual(local_exported(tc, E, o), 'my_data_desc-pipeline_ieeglab.json');
end

function test_same_names_of_other_recordings_are_not_replaced(tc)
% FieldTrip users often name every participant's file alike
d = fullfile(tc.TestData.tmp, 'ft'); f = cell(1, 3);
for k = [1 2 1]
    s = fullfile(d, sprintf('S%d', k)); if ~isfolder(s), mkdir(s); end
    data = struct('label', {{'A1'; 'A2'}}, 'fsample', 100, 'trial', {{zeros(2, 100), zeros(2, 100)}}, ...
        'time', {{(0:99)/100, (0:99)/100}}); %#ok<NASGU>
    save(fullfile(s, 'data.mat'), 'data');
    for h = 'lr', fclose(fopen(fullfile(s, [h 'h_pial.gii']), 'w')); end
    [~, EEG] = evalc('ieeglab_import_fieldtrip(fullfile(s, ''data.mat''))');
    EEG = local_new_dataset(EEG);
    tc.verifyNumElements(ieeglab_brain_surfaces(EEG, 'check_fit', false), 2, 'Found next to the data.');
    [~, f{k}] = evalc('ieeglab_export(EEG, fullfile(d, ''out''), struct(''formats'', {{''json'', ''mat''}}))');
end
tc.verifyTrue(endsWith(f{1}{1}, [filesep 'data_desc-pipeline_ieeglab.json']), 'The same recording again: replaced.');
tc.verifyTrue(endsWith(f{2}{1}, [filesep 'data_2_desc-pipeline_ieeglab.json']), f{2}{1});
tc.verifyNumElements(dir(fullfile(d, 'out', 'data*')), 4);
txt = fileread(f{1}{1});
tc.verifyFalse(contains(txt, 'S1'), 'The folder is not written in a file made to be shared.');
end

function test_participants_in_one_folder(tc)
% Files without BIDS names, all participants in one folder
d = fullfile(tc.TestData.tmp, 'flat'); mkdir(d);
P = cell(1, 2);
for k = 1:2
    E = tc.TestData.epoched{1}; E.ieeglab = rmfield(E.ieeglab, 'recording');
    for x = {'elec_tsv', 'events_tsv', 'channels_tsv', 'surf_files'}, if isfield(E.ieeglab.opt, x{1}), E.ieeglab.opt = rmfield(E.ieeglab.opt, x{1}); end, end
    E.filename = sprintf('patient%d.set', k); E.filepath = d; E.setname = 'raw'; E.subject = '';
    [~, E] = ieeglab_recording(E); P{k} = local_new_dataset(E);
end
files = fullfile(tc.TestData.root, 'tutorial', 'seeg', {'pial.L.surf.gii', 'pial.R.surf.gii'});
ieeglab_remembered_surfaces(P{1}, files);
tc.verifyEqual(ieeglab_remembered_surfaces(P{1}), files);
tc.verifyEmpty(ieeglab_remembered_surfaces(P{2}));
P{1}.setname = 'CARLA';
tc.verifyEqual(local_exported(tc, P{1}, struct('formats', {{'json'}}, 'verbose', false)), 'patient1_CARLA_desc-pipeline_ieeglab.json');
for s = {'sub-01_', 'sub-02_'}, for h = 'LR', fclose(fopen(fullfile(d, [s{1} h '_pial.surf.gii']), 'w')); end, end
E = P{1}; E.ieeglab.recording.file = fullfile(d, 'sub-01_task-x_ieeg.set');
[~, n] = cellfun(@fileparts, ieeglab_brain_surfaces(E, 'check_fit', false), 'UniformOutput', false);
tc.verifyEqual(sort(n), {'sub-01_L_pial.surf', 'sub-01_R_pial.surf'});
tc.verifyEmpty(ieeglab_brain_surfaces(P{2}, 'check_fit', false), 'They name other participants.');
end

function test_merge_does_not_take_the_events_of_its_first_run(tc)
E = tc.TestData.loaded{1};
[~, M] = evalc('pop_mergeset(E, E)');
tc.verifyEmpty(ieeglab_bids_sibling(M, 'events'));
tc.verifyEmpty(ieeglab_bids_sibling(M, 'channels'));
tc.verifyNotEmpty(ieeglab_bids_sibling(M, 'electrodes'), 'The contacts are the same.');
M.setname = 'both runs';
R = ieeglab_recording(M);
tc.verifyTrue(R.merged, 'Longer than its recording, whatever its name.');
R = ieeglab_recording(E);
tc.verifyFalse(R.merged);
end

function test_recording_from_another_system(tc)
for f = {'C:\d\sub-02\ieeg\sub-02_task-x_ieeg.vhdr', '/d/sub-02/ieeg/sub-02_task-x_ieeg.vhdr'}
    R = ieeglab_recording(struct('BIDS', struct('sourcefile', f{1})));
    tc.verifyEqual({R.name, R.label}, {'sub-02_task-x', '02'});
end
end

function n = local_exported(tc, E, o)
f = ieeglab_export(E, fullfile(tc.TestData.tmp, 'names'), o);
[~, a, b] = fileparts(f{1}); n = [a b];
end

function test_export_says_what_it_replaces(tc)
d = fullfile(tc.TestData.tmp, 'again'); E = tc.TestData.epoched{1};
t1 = evalc('ieeglab_export(E, d, struct(''formats'', {{''json''}}));');
t2 = evalc('ieeglab_export(E, d, struct(''formats'', {{''json''}}));');
tc.verifyFalse(contains(t1, 'replaced'));
tc.verifyTrue(contains(t2, 'replaced the file of that name'));
end

% ======================= menus =======================

function test_entries_that_only_draw_add_no_dataset(tc)
% EEGLAB's eeglab_new opens "Dataset info" when the text before the first '='
% of LASTCOM contains 'EEG'
code = fileread(fullfile(tc.TestData.root, 'eegplugin_ieeglab.m'));
for v = {'cb_vis_elec', 'cb_spectral'}
    line = regexp(code, ['^' v{1} '\s*=[^\r\n]*'], 'match', 'once', 'lineanchors');
    tc.verifyTrue(contains(line, 'add_to_hist'), v{1});
end
line = regexp(code, '^cb_spectral[^\r\n]*', 'match', 'once', 'lineanchors');
after = regexp(line, 'LASTCOM = regexprep.*?;(?='' catch)', 'match', 'once');
tc.assertNotEmpty(after);
[~, ~, LASTCOM] = evalc('pop_ieeglab_spectral(tc.TestData.epoched{1}, ''type'', ''spectrum'', ''plot'', false)');
tc.verifySubstring(LASTCOM, 'EEG = pop_ieeglab_spectral');      % the command line keeps the result
eval(regexprep(after, '''''', ''''));   % the quotes of the callback's text
tc.verifyTrue(startsWith(LASTCOM, 'pop_ieeglab_spectral(EEG, '), LASTCOM);
eq = find(LASTCOM == '=', 1);
tc.verifyTrue(isempty(eq) || ~contains(LASTCOM(1:eq), 'EEG'));
end

% ======================= FreeSurfer =======================

function test_freesurfer_input_checks(tc)
d = fullfile(tc.TestData.tmp, 'fs checks'); mkdir(d);
t1 = fullfile(d, 'T1w.nii'); fclose(fopen(t1, 'w'));
tc.verifyError(@() ieeglab_freesurfer(fullfile(d, 'none.nii'), d), 'ieeglab_freesurfer:noT1');
bad = fullfile(d, 'T1w.dcm'); fclose(fopen(bad, 'w'));
tc.verifyError(@() ieeglab_freesurfer(bad, d), 'ieeglab_freesurfer:format');
own = fullfile(d, 'sub-01'); mkdir(own); fclose(fopen(fullfile(own, 'pial.L.surf.gii'), 'w'));
tc.verifyError(@() ieeglab_freesurfer(t1, own, 'dry', true), 'ieeglab_freesurfer:exists');
end

function test_freesurfer_run(tc)
% From the T1 to the surfaces that Choose brain surfaces finds, with a stand-in
% for recon-all, in a folder whose name needs quoting
if ispc
    [bad, ~] = system('wsl.exe -e bash -c "exit 0"');
    tc.assumeEqual(bad, 0, 'No WSL here.');
end
root = fullfile(tc.TestData.tmp, 'it''s $my data'); fs = fullfile(root, 'fs');
ieeg = fullfile(root, 'ds', 'sub-09', 'ses-1', 'ieeg'); anat = fullfile(root, 'ds', 'sub-09', 'ses-1', 'anat');
for d = {fullfile(fs, 'bin'), ieeg, anat}, mkdir(d{1}); end
t1 = fullfile(anat, 'sub-09_ses-1_T1w.nii.gz'); local_write(t1, 'mri');
local_pial(fullfile(fs, 'pial'), [5 -3 2]);
local_write(fullfile(fs, 'SetUpFreeSurfer.sh'), sprintf('export SUBJECTS_DIR=/nowhere\n'));
local_write(fullfile(fs, 'bin', 'recon-all'), sprintf('%s\n', '#!/bin/bash', 'echo "ARGS $*"', ...
    'while [ $# -gt 0 ]; do case "$1" in -s) s=$2;; -sd) sd=$2;; -i) i=$2;; esac; shift; done', ...
    'd=$sd/$s; mkdir -p "$d/mri/orig" "$d/surf" "$d/scripts"', ...
    '[ -n "$i" ] && { [ -f "$i" ] || exit 9; cp "$i" "$d/mri/orig/001.mgz"; }', ...
    '[ -f "$FREESURFER_HOME/stop" ] && exit 1', ...
    'for h in lh rh; do cp "$FREESURFER_HOME/pial" "$d/surf/$h.pial.T1"; ln -sf "$h.pial.T1" "$d/surf/$h.pial"; done', ...
    'cp "$d/mri/orig/001.mgz" "$d/mri/T1.mgz"; touch "$d/scripts/recon-all.done"; exit 0'));
if ~ispc, system(sprintf('chmod +x "%s"', strrep(fullfile(fs, 'bin', 'recon-all'), '$', '\$'))); end
out = fullfile(root, 'ds', 'derivatives', 'freesurfer', 'sub-09');
work = [tc.TestData.tmp '_fs'];                   % no space: refused
if ispc, work = '/tmp/ieeglab_test_fs'; end      % links need a Linux file system
run = @() ieeglab_freesurfer(t1, out, 'fshome', fs, 'workdir', work, 'threads', 2, 'wait', true);

tc.verifyError(run, 'ieeglab_freesurfer:license', 'Said at once, not in the log.');
tc.verifyError(@() ieeglab_freesurfer(t1, out, 'fshome', root), 'ieeglab_freesurfer:notFound', 'Also when it would go on by itself.');
tc.verifyFalse(isfile(fullfile(out, 'ieeglab_freesurfer.log')));
local_write(fullfile(fs, 'license.txt'), 'x'); local_write(fullfile(fs, 'stop'), 'x');
tc.verifyError(run, 'ieeglab_freesurfer:failed', 'recon-all stopped.');
tc.verifyFalse(isfile(fullfile(out, 'surf', 'lh.pial')), 'No surface after a failure.');
delete(fullfile(fs, 'stop'));
tc.verifyError(@() ieeglab_freesurfer(t1, out, 'fshome', fs, 'workdir', [work ' x']), 'ieeglab_freesurfer:workdir');
mkdir(fullfile(out, 'surf')); local_write(fullfile(out, 'surf', 'lh.white'), 'mine');
try [~, R, com] = evalc('run()'); catch ME, tc.assertFail([ME.message newline fileread(fullfile(out, 'ieeglab_freesurfer.log'))]); end
log = fileread(R.log);
tc.verifySubstring(log, 'Starting again');
tc.verifySubstring(log, '-openmp 2');
tc.verifySubstring(log, 'DONE');
tc.verifyEqual(R.status, 0);
tc.verifyTrue(all(isfile(R.files)));
tc.verifySubstring(com, '''threads'', 2');
tc.verifyEqual(fileread(fullfile(out, 'surf', 'lh.white')), 'mine', 'Files already there stay.');
tc.verifyFalse(contains(log, ['-i ' strrep(root, '\', '/')]), 'The MRI is read from a path without spaces.');
tc.verifyError(run, 'ieeglab_freesurfer:exists', 'Never replaced.');

EEG = struct('filepath', ieeg, 'filename', 'sub-09_ses-1_task-x_ieeg.set', 'subject', '', ...
    'chanlocs', struct('labels', {'A1'}, 'X', {1}, 'Y', {1}, 'Z', {1}));
[files, info] = ieeglab_brain_surfaces(EEG, 'check_fit', false);
tc.verifyEqual(info.kind, 'participant');
tc.verifyEqual(sort(files), sort(R.files));
g = ieeglab_read_gifti(files{1});
tc.verifyEqual(g.vertices(1, :), [5 -3 2], 'AbsTol', 1e-6, 'In the space of the T1 (vertex 0 0 0 + cras).');
end

function test_freesurfer_runs_once(tc)
% Pressed again while the first run goes on
if ispc
    [bad, ~] = system('wsl.exe -e bash -c "exit 0"');
    tc.assumeEqual(bad, 0, 'No WSL here.');
end
root = fullfile(tc.TestData.tmp, 'twice'); fs = fullfile(root, 'fs'); mkdir(fullfile(fs, 'bin'));
t1 = fullfile(root, 'T1w.nii'); local_write(t1, 'mri'); local_write(fullfile(fs, 'license.txt'), 'x');
local_write(fullfile(fs, 'SetUpFreeSurfer.sh'), newline);
local_write(fullfile(fs, 'bin', 'recon-all'), sprintf('#!/bin/bash\necho STARTED\nsleep 12\nexit 1\n'));
if ~ispc, system(sprintf('chmod +x "%s"', fullfile(fs, 'bin', 'recon-all'))); end
work = [tc.TestData.tmp '_fs2']; if ispc, work = '/tmp/ieeglab_test_fs2'; end
out = fullfile(root, 'sub-01'); other = fullfile(root, 'other', 'sub-01');
go = @(o) ieeglab_freesurfer(t1, o, 'fshome', fs, 'workdir', work);
[~, R] = evalc('go(out)');
for k = 1:40, pause(0.25); if isfile(R.log) && contains(fileread(R.log), 'STARTED'), break; end, end
tc.verifySubstring(fileread(R.log), 'STARTED');
tc.verifyError(@() go(out), 'ieeglab_freesurfer:running');
tc.verifyError(@() go(other), 'ieeglab_freesurfer:running', 'The same MRI for another folder.');
tc.verifySubstring(fileread(R.log), 'STARTED', 'Its log is intact.');
for k = 1:80, pause(0.25); if contains(fileread(R.log), 'FAILED'), break; end, end
tc.verifySubstring(fileread(R.log), 'FAILED: recon-all stopped');
end

function local_write(f, txt)
fid = fopen(f, 'w'); fwrite(fid, txt); fclose(fid);
end

function local_pial(f, cras)
% The smallest FreeSurfer surface: a tetrahedron, with the volume information
V = [0 0 0; 1 0 0; 0 1 0; 0 0 1]; F = [0 1 2; 0 1 3; 0 2 3; 1 2 3];
fid = fopen(f, 'w', 'b');
fwrite(fid, [255 255 254], 'uint8'); fwrite(fid, sprintf('created by test\n\n'), 'char*1');
fwrite(fid, [size(V, 1) size(F, 1)], 'int32'); fwrite(fid, V', 'float32'); fwrite(fid, F', 'int32');
fwrite(fid, [2 0 20], 'int32');
fwrite(fid, sprintf(['valid = 1  # volume info valid\nfilename = T1.mgz\nvolume = 256 256 256\nvoxelsize = 1 1 1\n' ...
    'xras   = -1 0 0\nyras   = 0 0 -1\nzras   = 0 1 0\ncras   = %g %g %g\n'], cras), 'char*1');
fclose(fid);
end
