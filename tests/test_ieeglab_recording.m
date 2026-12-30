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

function test_exports_of_unknown_recordings_stay_apart(tc)
% As EEGLAB's EDF import leaves a dataset: no file name, no subject, always the same name
fmt = {{'tsv', 'json', 'mat'}, {'tsv'}, {'json'}, {'mat'}};
for i = 1:numel(fmt)
    d = fullfile(tc.TestData.tmp, sprintf('edf%d', i)); f = cell(1, 2); msg = f;
    for k = [1 2 1 2]
        E = local_edf(tc, k); o = struct('formats', {fmt{i}}); %#ok<NASGU>
        [msg{k}, f{k}] = evalc('ieeglab_export(E, d, o)');
    end
    n = [f{:}]; tc.verifyNumElements(unique(n), 2 * numel(fmt{i}), strjoin(fmt{i}));
    tc.verifyNumElements(dir(fullfile(d, '*_ieeglab.*')), numel(n), 'The same dataset again replaces its own files.');
    tc.verifyTrue(all(contains(f{1}, [filesep 'EDF_file_'])) && all(contains(f{2}, [filesep 'EDF_file_2_'])));
    tc.verifyFalse(contains(msg{1}, 'another recording'));
    tc.verifySubstring(msg{2}, 'another recording');
    tc.verifySubstring(msg{2}, 'EDF_file_2_*');
    if any(strcmp(fmt{i}, 'tsv'))
        for k = 1:2
            T = readtable(f{k}{contains(f{k}, 'desc-channels')}, 'FileType', 'text', 'Delimiter', '\t');
            tc.verifyEqual(height(T), local_edf(tc, k).nbchan);
        end
    end
end
end

function test_tsv_files_of_other_recordings_are_not_replaced(tc)
% Files of one name in two folders, and no json or mat to say whose results these are
d = fullfile(tc.TestData.tmp, 'tsv'); f = cell(1, 2);
for k = [1 2 1 2]
    E = local_edf(tc, k); E.filename = 'data.set'; E.filepath = fullfile(d, sprintf('S%d', k));
    [~, f{k}] = evalc('ieeglab_export(E, fullfile(d, ''out''), struct(''formats'', {{''tsv''}}))');
end
tc.verifyTrue(endsWith(f{1}{1}, [filesep 'data_desc-channels_ieeglab.tsv']));
tc.verifyTrue(endsWith(f{2}{1}, [filesep 'data_2_desc-channels_ieeglab.tsv']));
tc.verifyNumElements(dir(fullfile(d, 'out', '*.tsv')), 2);
end

function test_a_name_without_its_folder_is_not_an_identity(tc)
% data.set, or ieeg/data.set, opened in the folder of each participant
d = fullfile(tc.TestData.tmp, 'bare'); L = cell(2, 2); f = cell(1, 2);
here = pwd; c = onCleanup(@() cd(here));
for k = 1:2
    p = fullfile(d, sprintf('S%d', k)); mkdir(fullfile(p, 'ieeg'));
    E = local_edf(tc, 1); if k == 2, E.data = flip(E.data, 2); end
    evalc('pop_saveset(E, ''filename'', ''data.set'', ''filepath'', fullfile(p, ''ieeg''))');
    cd(p); [~, L{1, k}] = evalc('pop_loadset(''filename'', ''data.set'', ''filepath'', ''ieeg'')');
    cd('ieeg'); [~, L{2, k}] = evalc('pop_loadset(''data.set'')');
end
for r = 1:2
    for w = {pwd, fileparts(pwd), here}                % in the second participant's folders, then elsewhere
        cd(w{1}); n = {ieeglab_recording(L{r, 1}).id, ieeglab_recording(L{r, 2}).id};
        tc.verifyNotEqual(n{1}, n{2}, w{1});
        tc.verifyEqual(n{1}, ieeglab_recording(local_edf(tc, 1)).id, 'The data decide.');
    end
    cd(fullfile(d, 'S2', 'ieeg'));
end
for k = [1 2 1 2], [~, f{k}] = evalc('ieeglab_export(L{2, k}, fullfile(d, ''out''), struct(''formats'', {{''json''}}))'); end
tc.verifyNumElements(dir(fullfile(d, 'out', '*.json')), 2);
tc.verifyTrue(endsWith(f{2}{1}, [filesep 'data_2_desc-pipeline_ieeglab.json']));
end

function test_files_of_an_older_version_and_of_a_moved_recording(tc)
d = fullfile(tc.TestData.tmp, 'mixed'); E = local_edf(tc, 1); E.filename = 'data.set'; E.filepath = fullfile(d, 'S1');
[~, f] = evalc('ieeglab_export(E, d)');
tsv = f{contains(f, 'desc-channels')};
local_write(tsv, regexprep(fileread(tsv), '\t[^\t\n]*(?=\n)', ''));       % json and mat name the recording, the tsv does not
[msg, w] = evalc('ieeglab_export(E, d, struct(''overwrite'', false))');
tc.verifySubstring(msg, 'do not all say which recording');
tc.verifyTrue(all(contains(w, [filesep 'data_2_'])));
[~, err] = evalc('local_error(@() ieeglab_export(E, d, struct(''overwrite'', false)))');
tc.verifyEqual(err, 'ieeglab_export:exists', 'Refused from the second time.');
E.filepath = fullfile(d, 'moved');
msg = evalc('ieeglab_export(E, d);');
tc.verifySubstring(msg, 'or from this one in another file or folder');
% data left on disk: nothing to tell one from the other
E.filename = ''; E.data = 'data.fdt'; F = E; F.nbchan = 3; F.chanlocs = F.chanlocs(1:3); o = struct('formats', {{'json'}}); %#ok<NASGU>
[~, a] = evalc('ieeglab_export(E, d, o)'); [~, b] = evalc('ieeglab_export(F, d, o)');
tc.verifyNotEqual(a, b);
end

function test_files_that_do_not_say_their_recording_are_kept(tc)
% Written by iEEGLAB 1.3.1 or older, edited, or cut short
old = {'EDF_file_desc-pipeline_ieeglab.json', '{"dataset": {"filename": "", "setname": "EDF file"}}'
       'EDF_file_desc-pipeline_ieeglab.json', '{"dataset": {"recording_id": ""}}'
       'EDF_file_desc-pipeline_ieeglab.json', '{"dataset": {'
       'EDF_file_desc-channels_ieeglab.tsv',  sprintf('name\tx\nA1\t1\n')
       'EDF_file_desc-channels_ieeglab.tsv',  ''
       'EDF_file_desc-n1_ieeglab.tsv',        sprintf('site\nA1-A2\n')
       'EDF_file_ieeglab.mat',                'not a mat file'};
E = local_edf(tc, 1);
for i = 1:size(old, 1)
    d = fullfile(tc.TestData.tmp, sprintf('old%d', i)); mkdir(d); f = fullfile(d, old{i, 1}); local_write(f, old{i, 2});
    for again = 1:2
        [msg, w] = evalc('ieeglab_export(E, d)');
        tc.verifyTrue(all(contains(w, [filesep 'EDF_file_2_'])), 'Not a third set the second time.');
        tc.verifySubstring(msg, 'do not say which recording');
        tc.verifyEqual(fileread(f), old{i, 2}, old{i, 1});
    end
end
[msg, err] = evalc('local_error(@() ieeglab_export(E, d, struct(''overwrite'', false)))');
tc.verifyEqual(err, 'ieeglab_export:exists', 'Its own files, _2, are there.');
tc.verifyFalse(contains(msg, 'is written as'), 'Nothing was written.');
[~, w] = evalc('ieeglab_export(E, d, struct(''prefix'', ''EDF_file''))');
tc.verifyTrue(any(strcmp(w, f)), 'Replaced when asked.');
end

function test_identity_of_an_unknown_recording(tc)
id = @(E) ieeglab_recording(E).id;
E = local_edf(tc, 1);
tc.verifyNotEmpty(id(E));
tc.verifyEqual(id(local_edf(tc, 1)), id(E), 'Opened again.');
% the same through the steps of iEEGLAB, whatever their settings
o = struct('apply_epoch', true, 'epoch_window', [-500 1000], 'plot', false, 'verbose', false); %#ok<NASGU>
L = tc.TestData.loaded{1};
E.event = L.event; E.urevent = L.urevent;
[~, A] = evalc('ieeglab_load(E, struct(''elec_tsv'', '''', ''events_tsv'', '''', ''channels_tsv'', '''', ''chan_list'', {{E.chanlocs(1:12).labels}}))');
tc.verifyEqual(A.nbchan, 12);
tc.verifyEqual(id(A), id(E), 'Channels removed.');
[~, A] = evalc('ieeglab_preprocess(local_new_dataset(A), o)');
tc.verifyGreaterThan(A.trials, 1);
tc.verifyEqual(id(local_new_dataset(A)), id(E), 'Epoched.');
[~, A] = evalc('pop_ieeglab_reref(A, ''method'', ''car'')');
tc.verifyEqual(id(A), id(E), 'Re-referenced.');
C = E; C.event = []; C.urevent = [];                  % no stimulation: the average can be removed from continuous data
[~, A] = evalc('pop_ieeglab_reref(C, ''method'', ''car'')');
tc.verifyFalse(isequal(A.data, C.data));
tc.verifyEqual(id(A), id(E), 'Re-referenced, the first step of iEEGLAB.');
% the same montage, rate and length: another participant all the same
B = E; B.data = flip(E.data, 2);
tc.verifyNotEqual(id(B), id(E));
B = E; B.data(2:end, :) = flip(E.data(2:end, :), 2); B.data(1, :) = 0; A = E; A.data(1, :) = 0;
tc.verifyNotEqual(id(B), id(A), 'A flat channel first in both.');
B = E; B.data = complex(E.data, 1); tc.verifyNotEmpty(id(B), 'Complex data.');
% saved in a file since: named and told apart by it
A.ieeglab.recording = struct('file', '', 'setname', '', 'seconds', 1, 'id', 'x', 'merged', false);
A.filename = 'p1.set'; A.filepath = tc.TestData.tmp; B = A; B.filename = 'p2.set';
tc.verifyNotEqual(id(A), id(B));
tc.verifyFalse(ieeglab_recording(A).merged);
end

function test_identity_of_a_merge(tc)
% Runs 1 and 2, or 1 and 3: EEGLAB gives both the name 'Merged datasets' and what run 1 knew
for E = {tc.TestData.loaded{1}, local_edf(tc, 1)}
    [~, A] = ieeglab_recording(E{1}); B = A; B.data = flip(B.data, 2); %#ok<NASGU>
    [~, M] = evalc('pop_mergeset(A, A)'); [~, N] = evalc('pop_mergeset(A, B)');
    m = ieeglab_recording(M).id; n = ieeglab_recording(N).id;
    tc.verifyNumElements(unique({ieeglab_recording(A).id, m, n}), 3);
    [~, M] = ieeglab_recording(M); M.data = -M.data; M.setname = 'both runs';
    tc.verifyEqual(ieeglab_recording(M).id, m, 'Kept from then on.');
    tc.verifyTrue(ieeglab_recording(M).merged);
end
end

function test_identity_of_a_merge_merged_again(tc)
% Runs 1 and 2, seen by iEEGLAB, then run 3 or run 4: three datasets, not one
o = struct('apply_epoch', true, 'epoch_window', [-500 1000], 'plot', false, 'verbose', false); %#ok<NASGU>
known = tc.TestData.loaded{1}; edf = local_edf(tc, 1); edf.event = known.event; edf.urevent = known.urevent;
for E = {known, edf}
    X = {E{1}, E{1}, E{1}, E{1}}; X{2}.data = flip(X{1}.data, 2); X{3}.data = -X{1}.data; X{4}.data = -X{2}.data;
    P = X;
    for k = 1:4, [~, X{k}] = ieeglab_recording(X{k}); [~, P{k}] = evalc('ieeglab_preprocess(X{k}, o)'); end
    tc.assertGreaterThan(P{1}.trials, 1);
    for Y = {X, P}                                      % continuous, epoched
        Z = Y{1};
        [~, M] = evalc('pop_mergeset(Z{1}, Z{2})'); [~, M] = ieeglab_recording(M);
        r = M.ieeglab.recording;
        tc.verifyTrue(r.merged);
        tc.verifyEqual([r.trials, r.seconds], [M.trials, M.pnts * M.trials / M.srate], 'AbsTol', 1e-9);
        [~, M3] = evalc('pop_mergeset(M, Z{3})'); [~, M4] = evalc('pop_mergeset(M, Z{4})');
        id = cellfun(@(D) ieeglab_recording(D).id, {Z{1}, M, M3, M4}, 'UniformOutput', false);
        tc.verifyNumElements(unique(id), 4, strjoin(id));
        [~, M3] = ieeglab_recording(M3); M3.setname = 'three runs';
        tc.verifyEqual(ieeglab_recording(M3).id, id{3}, 'Kept until the next merge.');
        [~, A] = evalc('pop_mergeset(Z{1}, Z{2})'); [~, B] = evalc('pop_mergeset(Z{1}, Z{3})');
        A.setname = 'all runs'; B.setname = 'all runs';
        tc.verifyNotEqual(ieeglab_recording(A).id, ieeglab_recording(B).id, 'Whatever their name.');
    end
end
end

function test_one_file_saved_over_by_the_next_participant(tc)
% temp.set for all, opened by its full path: same name, montage, rate and length
d = fullfile(tc.TestData.tmp, 'over'); mkdir(d); f = cell(1, 2); id = cell(2, 2);
for k = [1 2 1 2]
    E = local_edf(tc, 1); if k == 2, E.data = flip(E.data, 2); end
    evalc('pop_saveset(E, ''filename'', ''temp.set'', ''filepath'', d)');
    [~, E] = evalc('pop_loadset(''filename'', ''temp.set'', ''filepath'', d)');
    [~, f{k}] = evalc('ieeglab_export(E, fullfile(d, ''out''), struct(''formats'', {{''json''}}))');
    % read by ieeglab_import: the file's own bytes, whatever part is read or done with it
    [~, A] = evalc('ieeglab_import(fullfile(d, ''temp.set''))');
    [~, B] = evalc('ieeglab_import(fullfile(d, ''temp.set''), ''time_range'', [0 2], ''channels'', {E.chanlocs(1:3).labels})');
    B.data = -B.data;
    id(k, :) = {ieeglab_recording(A).id, ieeglab_recording(B).id};
end
tc.verifyTrue(endsWith(f{1}{1}, [filesep 'temp_desc-pipeline_ieeglab.json']), f{1}{1});
tc.verifyTrue(endsWith(f{2}{1}, [filesep 'temp_2_desc-pipeline_ieeglab.json']), f{2}{1});
tc.verifyNumElements(dir(fullfile(d, 'out', '*.json')), 2);
tc.verifyEqual(id(:, 1), id(:, 2)); tc.verifyNotEqual(id{1, 1}, id{2, 1});
end

function test_steps_of_eeglab_keep_the_identity_of_a_file(tc)
% A file opened by its full path tells its recording, whatever was done in memory
d = fullfile(tc.TestData.tmp, 'steps'); mkdir(d); E = local_edf(tc, 1); %#ok<NASGU>
evalc('pop_saveset(E, ''filename'', ''rec.set'', ''filepath'', d)');
[~, E] = evalc('pop_loadset(''filename'', ''rec.set'', ''filepath'', d)');
id = ieeglab_recording(E).id;
[~, F] = evalc('pop_eegfiltnew(E, ''locutoff'', 1)');
tc.verifyEqual(ieeglab_recording(F).id, id, 'Filtered.');
[~, F] = evalc('pop_select(E, ''nochannel'', {E.chanlocs(1).labels})');
tc.verifyEqual(ieeglab_recording(F).id, id, 'A contact removed.');
M = E; M.data = [E.data E.data]; M.pnts = size(M.data, 2); M.setname = 'both';     % merged before iEEGLAB saw it
M.event = struct('type', 'boundary', 'latency', E.pnts + 0.5, 'duration', NaN);
tc.verifyNotEqual(ieeglab_recording(M).id, id, 'Merged.');
for k = 2:3                                                % after EEGLAB's BIDS import, which gives the source file
    M.data(:, E.pnts + 1:end) = E.data * k; M.BIDS.sourcefile = fullfile(d, 'rec.set'); u{k} = ieeglab_recording(M).id; %#ok<AGROW>
end
tc.verifyNumElements(unique([{id} u(2:3)]), 3, 'Runs 1 and 2 merged, 1 and 3, and run 1.');
B = E; B.event = struct('type', 'boundary', 'latency', 1, 'duration', NaN);         % made from a BrainVision file
[~, F] = evalc('pop_eegfiltnew(B, ''locutoff'', 1)');
tc.verifyEqual(ieeglab_recording(B).id, id); tc.verifyEqual(ieeglab_recording(F).id, id);
% epochs made continuous again: EEGLAB puts a boundary event between them
[~, E] = ieeglab_recording(E);
E.event = struct('type', 's', 'latency', num2cell(round(E.srate) * (1:3)), 'duration', 0);
[~, P] = evalc('pop_epoch(eeg_checkset(E, ''eventconsistency''), {''s''}, [-0.2 0.5])');
[~, P] = ieeglab_recording(P);
[~, C] = evalc('eeg_epoch2continuous(P)');
tc.assertEqual(nnz(strcmp({C.event.type}, 'boundary')), 2);
R = ieeglab_recording(C); tc.verifyEqual(R.id, id); tc.verifyFalse(R.merged);
[~, M] = evalc('pop_mergeset(C, C)'); M.setname = 'both';
R = ieeglab_recording(M); tc.verifyNotEqual(R.id, id); tc.verifyTrue(R.merged);
% a MEF3 recording is a folder: the names and sizes of its files
s = fullfile(d, 'temp.mefd'); mkdir(fullfile(s, 'LA1.timd')); X = local_edf(tc, 1); X.BIDS.sourcefile = s;
id = cell(1, 3); n = [100 120 100];
for k = 1:3
    local_write(fullfile(s, 'LA1.timd', 'LA1.tdat'), repmat('x', 1, n(k))); X.data = X.data * 2;
    id{k} = ieeglab_recording(X).id;
end
tc.verifyEqual(id{1}, id{3}); tc.verifyNotEqual(id{1}, id{2});
end

function test_identity_of_a_merge_after_a_cut(tc)
% Cut or epoched in EEGLAB after iEEGLAB saw it, then merged and renamed: no longer
% than the recording was, but EEGLAB marks where it joined the two
known = tc.TestData.loaded{1}; edf = local_edf(tc, 1); edf.event = known.event; edf.urevent = known.urevent;
bare = local_edf(tc, 1); bare.event = []; bare.urevent = [];
half = @(X) pop_select(X, 'point', [1 floor(X.pnts / 3)]);
types = unique({known.event.type}); types = types(1:min(3, numel(types)));
epo = @(X) pop_epoch(X, types, [-0.2 0.4]);
for c = {known, half, 'cut'; edf, half, 'cut, no file'; bare, half, 'no events'; known, epo, 'epoched'; edf, epo, 'epoched, no file'}'
    X = {c{1}, c{1}, c{1}}; X{2}.data = flip(c{1}.data, 2); X{3}.data = -c{1}.data;
    P = X; g = c{2};
    for k = 1:3, [~, X{k}] = ieeglab_recording(X{k}); [~, P{k}] = evalc('g(X{k})'); end
    tc.verifyEqual(ieeglab_recording(P{1}).id, ieeglab_recording(X{1}).id, [c{3} ', before the merge.']);
    tc.verifyFalse(ieeglab_recording(P{1}).merged, c{3});
    [~, M] = evalc('pop_mergeset(P{1}, P{2})'); [~, N] = evalc('pop_mergeset(P{1}, P{3})');
    M.setname = 'both runs'; N.setname = 'both runs';
    tc.verifyLessThanOrEqual(M.pnts * M.trials, c{1}.pnts * max(1, 10 * (M.trials > 1)));
    tc.verifyTrue(ieeglab_recording(M).merged, c{3});
    id = {ieeglab_recording(X{1}).id, ieeglab_recording(M).id, ieeglab_recording(N).id};
    tc.verifyNumElements(unique(id), 3, c{3});
    [~, M] = ieeglab_recording(M); M.data = -M.data;
    tc.verifyEqual(ieeglab_recording(M).id, id{2}, [c{3} ', kept from then on.']);
end
% pauses of the recording, rows of events.tsv and cuts are not merges
[~, B] = evalc('pop_loadset(''filename'', [tc.TestData.names{1} ''_ieeg.set''], ''filepath'', fullfile(tc.TestData.root, ''tutorial'', ''seeg''))');
B.event = struct('type', 'boundary', 'latency', 500.5, 'duration', NaN); B.urevent = [];
[~, B] = ieeglab_recording(B); id = B.ieeglab.recording.id;
[~, L] = evalc('ieeglab_load(B, struct(''event_field'', ''electrical_stimulation_site''))');
[~, C] = evalc('eeg_eegrej(L, [100 200; 3000 3100])');
tc.verifyEqual({ieeglab_recording(L).id, ieeglab_recording(C).id}, {id, id});
tc.verifyFalse(ieeglab_recording(C).merged);
end

function test_downsampling_a_recording_with_breaks_keeps_its_identity(tc)
% The resampler rounds every stretch between breaks up: the data get longer
E = local_edf(tc, 1); n = E.pnts;
E.event = struct('type', 'boundary', 'latency', num2cell(round(linspace(50, n - 50, 150)) + 0.5), 'duration', NaN); E.urevent = [];
d = fullfile(tc.TestData.tmp, 'breaks'); o = struct('formats', {{'json'}}); %#ok<NASGU>
[~, E] = ieeglab_recording(E); id = E.ieeglab.recording.id;
for fs = [100 64]
    [~, X] = evalc('pop_resample(E, fs)');
    tc.assertGreaterThan(X.pnts / X.srate - n / E.srate, 0.1);
    [R, X] = ieeglab_recording(X);
    tc.verifyFalse(R.merged); tc.verifyEqual(R.id, id);
    [~, f] = evalc('ieeglab_export(X, d, o)');
    tc.verifyFalse(contains(f{1}, '_2_'), f{1});
end
[~, X] = evalc('ieeglab_preprocess(E, struct(''apply_ds'', true, ''downsample'', 100, ''plot'', false, ''verbose'', false))');
tc.verifyEqual(ieeglab_recording(X).id, id); tc.verifyFalse(ieeglab_recording(X).merged);
end

function test_identity_of_merged_imports_renamed_at_once(tc)
% No step of iEEGLAB between the import, the merge and the new name
d = fullfile(tc.TestData.tmp, 'imports'); mkdir(d); X = cell(2, 3);
for k = 1:3
    E = local_edf(tc, 1); if k > 1, E.data = flip(E.data, k - 1) * k; end
    f = sprintf('run%d.set', k); evalc('pop_saveset(E, ''filename'', f, ''filepath'', d)');
    [~, X{1, k}] = evalc('ieeglab_import(fullfile(d, f))');
    [~, X{2, k}] = evalc('pop_loadset(''filename'', f, ''filepath'', d)');
end
for r = 1:2
    id = cell(1, 3); id{1} = ieeglab_recording(X{r, 1}).id;
    for k = 2:3
        [~, M] = evalc('pop_mergeset(X{r, 1}, X{r, k})'); M.setname = 'all runs'; id{k} = ieeglab_recording(M).id;
        if r == 1, tc.verifyTrue(ieeglab_recording(M).merged); end
    end
    tc.verifyNumElements(unique(id), 3);
end
tc.verifyMatches(id{1}, '^r[0-9a-f]{8}$', 'A letter first: some would be read as numbers.');
end

function EEG = local_edf(tc, k)
EEG = tc.TestData.loaded{k};
EEG.filename = ''; EEG.filepath = ''; EEG.setname = 'EDF file'; EEG.subject = '';
EEG = rmfield(EEG, intersect(fieldnames(EEG), {'BIDS', 'ieeglab'}));
end

function id = local_error(f)
id = '';
try f(); catch ME, id = ME.identifier; end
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
