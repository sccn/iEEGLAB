function tests = test_ieeglab_import
% ieeglab_import: reading part of a raw recording (channel types, stimulation
% sites, time range) and loading its sidecars afterwards. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
tc.TestData.dir = fullfile(root, 'tutorial', 'seeg');
tc.TestData.set = fullfile(tc.TestData.dir, 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set');
tc.TestData.O = pop_loadset('filename', 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set', ...
    'filepath', tc.TestData.dir, 'verbose', 'off');
tc.TestData.tmp = tempname; mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
if isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
end

function test_info_reads_no_data(tc)
info = ieeglab_import(tc.TestData.set, 'info', true);
tc.verifyEqual(info.labels, {tc.TestData.O.chanlocs.labels});
tc.verifyEqual(info.srate, tc.TestData.O.srate);
tc.verifyEqual(info.pnts, tc.TestData.O.pnts);
tc.verifyEqual(info.sites, {'RA2-RA3','RA3-RA4','RA4-RA5'});
tc.verifyEqual(sum(info.site_counts), 34);
tc.verifyTrue(all(strcmp(info.types, 'SEEG')));
end

function test_whole_recording_is_single_and_identical(tc)
O = tc.TestData.O;
[~, E, com] = evalc('ieeglab_import(tc.TestData.set)');
tc.verifyClass(E.data, 'single');
tc.verifyEqual(E.data, single(O.data));
tc.verifyEqual({E.chanlocs.labels}, {O.chanlocs.labels});
tc.verifyEqual(E.subject, 'sub-02');
tc.verifySubstring(com, 'ieeglab_import(');
EEG = [];
evalc(com);                                          % the history line runs
tc.verifyEqual(EEG.data, E.data);
end

function test_sites_read_only_their_stretch(tc)
% Only the stretch around the pulses of one site, and after loading the
% sidecars only that site's events, at the right samples.
O = tc.TestData.O;
[~, E] = evalc('ieeglab_import(tc.TestData.set, ''sites'', {''RA3-RA4''})');
s0 = E.etc.ieeglab_import.first_sample;
tc.verifyLessThan(E.pnts, O.pnts / 2);
tc.verifyEqual(E.data, single(O.data(:, s0 + (1:E.pnts))));
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''electrical_stimulation_site''))');
ty = cellfun(@(x) char(string(x)), {L.event.type}, 'UniformOutput', false);
tc.verifyEqual(unique(ty), {'RA3-RA4'});
ev = readtable(fullfile(tc.TestData.dir, 'sub-02_ses-ieeg01_task-ccep_run-01_events.tsv'), 'FileType','text', 'Delimiter','\t');
on = ev.onset(strcmp(ev.electrical_stimulation_site, 'RA3-RA4') & ~strcmpi(ev.status, 'bad'));
tc.verifyEqual(numel(L.event), numel(on));
tc.verifyEqual(([L.event.latency] - 1) / L.srate + s0 / L.srate, on', 'AbsTol', 0.5 / L.srate);
end

function test_time_range_shifts_events(tc)
[~, E] = evalc('ieeglab_import(tc.TestData.set, ''time_range'', [30 90])');
tc.verifyEqual(E.pnts, 60 * E.srate);
tc.verifyEqual(E.etc.ieeglab_import.onset_shift_s, 30);
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''electrical_stimulation_site''))');
ev = readtable(fullfile(tc.TestData.dir, 'sub-02_ses-ieeg01_task-ccep_run-01_events.tsv'), 'FileType','text', 'Delimiter','\t');
in = ev.onset >= 30 & ev.onset <= 90 - 1 / E.srate & ~strcmpi(ev.status, 'bad') & ~strcmpi(ev.electrical_stimulation_site, 'n/a');
tc.verifyEqual(numel(L.event), nnz(in));
tc.verifyEqual(([L.event.latency] - 1) / L.srate, ev.onset(in)' - 30, 'AbsTol', 0.5 / L.srate);
end

function test_stretch_without_events(tc)
% A stretch of the recording where no event can be placed loads as continuous
% data: either no row of events.tsv falls in it, or the rows that do have no
% value in the event column (one such row stopped ieeglab_load). The breaks of
% the data are kept. Simulated signals.
fs = 200; n = 60 * fs;
d = fullfile(tc.TestData.tmp, 'noevents'); mkdir(d);
S = eeg_emptyset();
S.data = single([sin(2 * pi * 7 * (0:n-1) / fs); cos(2 * pi * 11 * (0:n-1) / fs)]);
S.nbchan = 2; S.pnts = n; S.trials = 1; S.srate = fs; S.xmin = 0;
S.chanlocs = struct('labels', {'LA1', 'LA2'});
S = eeg_checkset(S);
evalc('pop_saveset(S, ''filename'', ''sub-01_task-sim_ieeg.set'', ''filepath'', d)');
local_write(fullfile(d, 'sub-01_task-sim_channels.tsv'), sprintf('name\ttype\nLA1\tSEEG\nLA2\tSEEG\n'));
local_write(fullfile(d, 'sub-01_task-sim_electrodes.tsv'), sprintf('name\tx\ty\tz\nLA1\t1\t0\t0\nLA2\t2\t0\t0\n'));
local_write(fullfile(d, 'sub-01_task-sim_events.tsv'), ...
    ['onset' 9 'duration' 9 'trial_type' 9 'electrical_stimulation_site' 10 ...
     '5' 9 '2' 9 'sleep' 9 'n/a' 10 ...
     '25' 9 '2' 9 'sleep' 9 'n/a' 10 '28' 9 '2' 9 'sleep' 9 'n/a' 10 ...
     '50' 9 '0' 9 'stim' 9 'LA1-LA2' 10]);
f = fullfile(d, 'sub-01_task-sim_ieeg.set');
% stretch, rows of events.tsv in it, what the command window says
cases = {[0 10],  1, 'No event placed: no event in these data has a value in column "electrical_stimulation_site"'
         [20 30], 2, 'No event placed: no event in these data has a value in column "electrical_stimulation_site"'
         [10 20], 0, '0 of 4 events fall in it'};
for c = 1:size(cases, 1)
    [~, E] = evalc('ieeglab_import(f, ''time_range'', cases{c, 1})');
    msg = sprintf('%d row(s) in the stretch', cases{c, 2});
    [out, L] = evalc('ieeglab_load(E, struct())');
    tc.verifySubstring(regexprep(out, '\s+', ' '), cases{c, 3}, msg);
    tc.verifyEmpty(L.event, msg);
    tc.verifyEqual(height(L.ieeglab.opt.events), 0, msg);
    tc.verifyEqual(L.data, E.data, msg);
    tc.verifyEqual(ieeglab_detect_mode(L), 'continuous', msg);
    % the breaks of the data (as EEGLAB marks a cut) stay, at their place,
    % also after a second load, and when a type of event is asked for
    B = E; B.event = struct('type', 'boundary', 'latency', {400.5, 1000.5, 1500.5}, 'duration', 100);
    [~, L] = evalc('ieeglab_load(B, struct())');
    [~, L2] = evalc('ieeglab_load(L, struct())');
    [~, L3] = evalc('ieeglab_load(B, struct(''event_to_keep'', {{''LA1-LA2''}}))');
    for X = {L, L2, L3}
        tc.verifyEqual({X{1}.event.type}, repmat({'boundary'}, 1, 3), msg);
        tc.verifyEqual([X{1}.event.latency], [400.5 1000.5 1500.5], msg);
        tc.verifyEqual(height(X{1}.ieeglab.opt.events), 0, msg);
    end
    % the next step says that there are no events, and goes on
    opt = struct('apply_epoch', true, 'plot', false);
    P = tc.verifyWarning(@() local_quiet_preprocess(L, opt), 'ieeglab_preprocess:continuousMode', msg);
    tc.verifyEqual(P.trials, 1, msg);
end
% one row without a value, in a file without a duration column
g = fullfile(d, 'noduration.tsv');
local_write(g, sprintf('onset\ttrial_type\n5\tn/a\n50\tsleep\n'));
[~, E] = evalc('ieeglab_import(f, ''time_range'', [0 10])');
[~, L] = evalc('ieeglab_load(E, struct(''events_tsv'', g))');
tc.verifyEmpty(L.event);
E.event = struct('type', 'boundary', 'latency', {400.5, 1000.5}, 'duration', 100);
[~, L] = evalc('ieeglab_load(E, struct(''events_tsv'', g))');
tc.verifyEqual([L.event.latency], [400.5 1000.5]);
% the same rows are placed with a column that has values
[~, E] = evalc('ieeglab_import(f, ''time_range'', [20 30])');
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''trial_type''))');
tc.verifyEqual({L.event.type}, {'sleep', 'sleep'});
tc.verifyEqual([L.event.latency], [5 8] * fs + 1);
end

function EEG = local_quiet_preprocess(EEG, opt)
[~, EEG] = evalc('ieeglab_preprocess(EEG, opt)');
end

function test_channel_types_and_labels(tc)
% Brain channels only by default; 'all' and explicit labels otherwise.
d = fullfile(tc.TestData.tmp, 'types'); copyfile(tc.TestData.dir, d);
f = fullfile(d, 'sub-02_ses-ieeg01_task-ccep_run-01_channels.tsv');
ct = readtable(f, 'FileType','text', 'Delimiter','\t', 'TextType','char');
ct.type(2) = {'EEG'}; ct.type(5) = {'ECG'};
writetable(ct, f, 'FileType','text', 'Delimiter','\t');
setf = fullfile(d, 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set');
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2])');
tc.verifyEqual({E.chanlocs.labels}, ct.name(setdiff(1:height(ct), [2 5]))');
tc.verifyEqual(E.etc.ieeglab_import.recording_channels, ct.name', ...
    'Every channel of the recording, in channels.tsv order (the blocks of varsubset).');
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2], ''types'', ''all'')');
tc.verifyEqual(E.nbchan, height(ct));
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2], ''types'', {''EEG'',''ECG''})');
tc.verifyEqual({E.chanlocs.labels}, ct.name([2 5])');
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2], ''channels'', {''RA3'',''RA1''})');
tc.verifyEqual({E.chanlocs.labels}, {'RA3','RA1'});
tc.verifyEqual(E.data, single(tc.TestData.O.data([3 1], 1:2 * E.srate)));
tc.verifyError(@() ieeglab_import(setf, 'types', {'DBS'}, 'verbose', false), 'ieeglab_import:noType');
tc.verifyError(@() ieeglab_import(setf, 'sites', {'ZZ1-ZZ2'}, 'verbose', false), 'ieeglab_import:unknownSite');
end

function test_labels_that_differ_by_leading_zeros(tc)
% The recording says RA1, the sidecars RA01 (as in ds004194): the channel takes
% the sidecars' name, and its data stay its own
O = tc.TestData.O;
d = fullfile(tc.TestData.tmp, 'zeros'); mkdir(d);
E = O; E.data = E.data(1:4, 1:1000); E.pnts = 1000; E.nbchan = 4; E.chanlocs = E.chanlocs(1:4); E.event = []; E.urevent = [];
new = {'G1', 'G10', 'H2', 'H02'}; [E.chanlocs.labels] = new{:};
E = eeg_checkset(E);
evalc('pop_saveset(E, ''filename'', ''sub-01_task-x_ieeg.set'', ''filepath'', d)');
local_write(fullfile(d, 'sub-01_task-x_channels.tsv'), sprintf('name\ttype\nG01\tECOG\nG10\tECOG\nH02\tSEEG\n'));
[~, I] = evalc('ieeglab_import(fullfile(d, ''sub-01_task-x_ieeg.set''))');
tc.verifyEqual({I.chanlocs.labels}, {'G01', 'G10', 'H02'}, 'H2 stays apart from H02, which has its own row.');
tc.verifyEqual(I.data, single(E.data([1 2 4], :)));
end

function test_labels_with_a_system_prefix(tc)
% The recording says POL G1 (Nihon Kohden EDF, as in ds003876), the sidecars G1:
% the types of channels.tsv apply, so the ECG channel is left out
O = tc.TestData.O;
d = fullfile(tc.TestData.tmp, 'prefix'); mkdir(d);
E = O; E.data = E.data(1:4, 1:1000); E.pnts = 1000; E.nbchan = 4; E.chanlocs = E.chanlocs(1:4); E.event = []; E.urevent = [];
new = {'POL G1', 'POL G2', 'POL EKG1', 'EEG H1'}; [E.chanlocs.labels] = new{:};
E = eeg_checkset(E);
evalc('pop_saveset(E, ''filename'', ''sub-01_task-y_ieeg.set'', ''filepath'', d)');
local_write(fullfile(d, 'sub-01_task-y_channels.tsv'), sprintf('name\ttype\nG1\tECOG\nG2\tECOG\nEKG1\tECG\nH1\tSEEG\n'));
[~, I] = evalc('ieeglab_import(fullfile(d, ''sub-01_task-y_ieeg.set''))');
tc.verifyEqual({I.chanlocs.labels}, {'G1', 'G2', 'H1'});
tc.verifyEqual(I.data, single(E.data([1 2 4], :)));
end

function test_edf_subset_of_channels(tc)
% EDF read through pop_biosig: a subset of the channels (types of channels.tsv),
% each with its own data, including a quiet last channel (pop_biosig takes such
% a channel for a trigger channel)
tc.assumeTrue(exist('pop_writeeeg', 'file') == 2 && exist('sopen', 'file') == 2, 'Biosig not installed');
d = fullfile(tc.TestData.tmp, 'edf'); mkdir(d);
fs = 256; n = 20 * fs; rng(7);
X = 100 * randn(5, n); X(5, :) = 50 * round(sin(2 * pi * (1:n) / fs));   % few distinct values
E = eeg_emptyset(); E.data = X; E.nbchan = 5; E.pnts = n; E.trials = 1; E.srate = fs; E.xmin = 0;
E.chanlocs = struct('labels', {'POL G1', 'POL G2', 'POL EKG1', 'POL G3', 'POL G4'});
E = eeg_checkset(E);
f = fullfile(d, 'sub-01_task-rest_ieeg.edf');
evalc('pop_writeeeg(E, f, ''TYPE'', ''EDF'')');
local_write(fullfile(d, 'sub-01_task-rest_channels.tsv'), ...
    sprintf('name\ttype\nG1\tECOG\nG2\tECOG\nEKG1\tECG\nG3\tECOG\nG4\tECOG\n'));
[~, I] = evalc('ieeglab_import(f)');
tc.verifyEqual({I.chanlocs.labels}, {'G1', 'G2', 'G3', 'G4'});
tc.verifyEqual(I.pnts, n);
tc.verifyEqual(double(I.data), X([1 2 4 5], :), 'AbsTol', 0.05 * max(abs(X(:))) / 100);   % EDF stores 16 bits
% the ECG channel is kept aside, not as a channel, and put back on request
tc.verifyEqual(I.ieeglab.heart.labels, {'EKG1'});
tc.verifyEqual(I.ieeglab.heart.types, {'ECG'});
tc.verifyEqual(double(I.ieeglab.heart.data), X(3, :), 'AbsTol', 0.05 * max(abs(X(:))) / 100);
A = ieeglab_add_heart(I, false);
tc.verifyEqual({A.chanlocs.labels}, {'G1', 'G2', 'G3', 'G4', 'EKG1'});
tc.verifyEqual(A.chanlocs(5).type, 'ECG');
tc.verifyEqual(double(A.data(5, :)), X(3, :), 'AbsTol', 0.05 * max(abs(X(:))) / 100);
tc.verifyFalse(isfield(A.ieeglab, 'heart'));
% after downsampling: resampled to the new rate, same time course
[~, R] = evalc('pop_resample(I, 128)');
R = ieeglab_add_heart(R, false);
tc.verifyEqual(R.nbchan, 5);
tc.verifyEqual(size(R.data, 2), R.pnts);
[~, x2] = evalc('pop_resample(setfield(setfield(setfield(I, ''data'', single(X(3, :))), ''nbchan'', 1), ''chanlocs'', struct(''labels'', ''x'')), 128)');
tc.verifyGreaterThan(corr(double(R.data(5, :))', double(x2.data)'), 0.99);
% cut or epoched data: refused
C = I; C.data = C.data(:, 1:end-fs); C.pnts = size(C.data, 2);
tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:length');
% 'heart', false: nothing kept aside
[~, J] = evalc('ieeglab_import(f, ''heart'', false)');
tc.verifyFalse(isfield(J, 'ieeglab') && isfield(J.ieeglab, 'heart'));
end

function test_heart_refused_after_any_cut(tc)
% The ECG goes back on the contacts only when no stretch was cut out since the
% import, however short: the heartbeats after a cut would be shifted. The first
% contact holds the signal of the ECG, so any shift shows.
fs = 2048;
[f, x] = local_heart_recording(tc, 'cut', fs, 30 * fs + 4, '');
[~, I] = evalc('ieeglab_import(f)');
n = I.pnts;
% data that were not cut: the ECG stays on the contact, to the sample
local_verify_aligned(tc, I);
for rate = [512 500 256]
    [~, R] = evalc('pop_resample(I, rate)');
    local_verify_aligned(tc, R);
    local_verify_aligned(tc, local_first_import(R));
end
[~, R] = evalc('pop_resample(pop_resample(I, 1000), 256)');   % in two steps: other filters, same timing
A = ieeglab_add_heart(R, false);
c = xcorr(double(A.data(3, :)), double(A.data(1, :)), 5, 'coeff');
[m, k] = max(c);
tc.verifyEqual(k, 6, 'No lag.');
tc.verifyGreaterThan(m, 0.99);
[~, P] = evalc('pop_reref(pop_eegfiltnew(I, ''locutoff'', 0.5), [])');
A = ieeglab_add_heart(P, false);
tc.verifyEqual(double(A.data(end, :)), x, 'AbsTol', 1e-3, 'Filter and re-reference: ECG as recorded.');
% cuts: in the middle, one sample, at the start, at the end, by a time selection
C = cell(1, 5);
[~, C{1}] = evalc('eeg_eegrej(I, [20001 20100])');
[~, C{2}] = evalc('eeg_eegrej(I, [20001 20001])');
[~, C{3}] = evalc('eeg_eegrej(I, [1 100])');
[~, C{4}] = evalc('eeg_eegrej(I, [n-99 n])');
[~, C{5}] = evalc('pop_select(I, ''time'', [0.05 30])');
for k = 1:numel(C)
    tc.verifyError(@() ieeglab_add_heart(C{k}, false), 'ieeglab_add_heart:cut');
    tc.verifyError(@() ieeglab_add_heart(local_first_import(C{k}), false), 'ieeglab_add_heart:cut');
    % events deleted or replaced since: only the number of samples tells
    D = C{k}; D.event = [];
    tc.verifyError(@() ieeglab_add_heart(D, false), 'ieeglab_add_heart:length');
    D.event = struct('type', 'stim', 'latency', 5000);
    tc.verifyError(@() ieeglab_add_heart(D, false), 'ieeglab_add_heart:length');
end
[~, R] = evalc('pop_resample(C{1}, 512)');
tc.verifyError(@() ieeglab_add_heart(R, false), 'ieeglab_add_heart:cut');
R.event = [];
tc.verifyError(@() ieeglab_add_heart(R, false), 'ieeglab_add_heart:length');
% a cut that the rounding of the resampler hides: only its boundary event tells
% (EEGLAB deletes one shorter than a sample when it is the first event)
S = I; S.event = struct('type', 'stim', 'latency', 1000, 'duration', 0);
[~, R] = evalc('pop_resample(eeg_eegrej(eeg_checkset(S, ''eventconsistency''), [20001 20003]), 512)');
tc.assertEqual(R.pnts, ceil(n / 4));
tc.verifyError(@() ieeglab_add_heart(R, false), 'ieeglab_add_heart:cut');
% the heart channel is already a channel: nothing to place, whatever was cut
A = ieeglab_add_heart(I, false); A.ieeglab = I.ieeglab;
[~, A] = evalc('eeg_eegrej(A, [20001 20100])');
D = tc.verifyWarning(@() ieeglab_add_heart(A, false), 'ieeglab_add_heart:exists');
tc.verifyEqual(D.data, A.data); tc.verifyFalse(isfield(D.ieeglab, 'heart'));
% more data than were imported
[~, M] = evalc('pop_mergeset(I, I)');
M.ieeglab = I.ieeglab;
tc.verifyError(@() ieeglab_add_heart(M, false), 'ieeglab_add_heart:length');
end

function test_heart_with_breaks_of_the_recording(tc)
% Breaks that the recording itself has (rows of events.tsv, pauses of a
% BrainVision recording) are not cuts. The resampler works between them and
% rounds every stretch up: the ECG gets the same breaks to stay on the contacts.
fs = 2048; n = 30 * fs + 5;
at = [3001 9002 15003 21006 30001 38003 45002 52005];        % first sample after each break
on = (at - 1.5) / fs;                                         % as EEGLAB exports a boundary event to BIDS
tsv = sprintf('onset\tduration\ttrial_type\n1\t0\tstim\n');
for k = 1:numel(at), tsv = [tsv sprintf('%.9f\t%.9f\tboundary\n', on(k), k / fs)]; end %#ok<AGROW>
f = local_heart_recording(tc, 'tsvbreaks', fs, n, tsv);
[~, I] = evalc('ieeglab_import(f)');
[~, I] = evalc('ieeglab_load(I, struct(''event_field'', ''trial_type''))');
tc.assertEqual(nnz(strcmp({I.event.type}, 'boundary')), numel(at));
V = local_with_pauses(tc, 'vhdrbreaks', fs, n, at);
tc.assertGreaterThanOrEqual(nnz(strcmp({V.event.type}, 'boundary')), numel(at));
for D = {I, V}
    local_verify_aligned(tc, D{1});
    [~, R] = evalc('pop_resample(D{1}, 256)');
    tc.assertGreaterThan(R.pnts, ceil(n / 8) + 2);            % rounded up between the breaks
    local_verify_aligned(tc, R);
    E = R; E.event = [];                                      % deleted after it: a cut could hide
    tc.verifyError(@() ieeglab_add_heart(E, false), 'ieeglab_add_heart:breaks');
    E = D{1}; E.event = [];                                   % deleted, not resampled: the data are whole
    local_verify_aligned(tc, E);
    E = D{1}; E.event = [];                                   % deleted before it: as if a stretch were missing
    [~, E] = evalc('pop_resample(E, 256)');
    tc.verifyError(@() ieeglab_add_heart(E, false), 'ieeglab_add_heart:length');
    % in two steps, samples are added at the breaks: the ECG would drift
    [~, E] = evalc('pop_resample(pop_resample(D{1}, 1000), 256)');
    tc.assertGreaterThan(E.pnts, R.pnts);
    tc.verifyError(@() ieeglab_add_heart(E, false), 'ieeglab_add_heart:length');
    tc.verifyError(@() ieeglab_add_heart(local_first_import(E), false), 'ieeglab_add_heart:length');
    % a stretch cut out besides, also one as long as a break of the recording (3 samples)
    for last = [25100 25003]
        [~, C] = evalc('eeg_eegrej(D{1}, [25001 last])');
        tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:cut');
        [~, C] = evalc('pop_resample(C, 256)');
        tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:cut');
    end
end
% breaks without a duration, and only the stimuli kept: eeg_checkset drops a break
tsv = sprintf('onset\tduration\ttrial_type\n1\t0\trest\n3.3001\tn/a\tboundary\n7.7703\tn/a\tboundary\n%s', ...
    sprintf('%d\t0\tstim\n', 10:2:28));
f = local_heart_recording(tc, 'keepstim', fs, n, tsv);
[~, K] = evalc('ieeglab_load(ieeglab_import(f), struct(''event_field'', ''trial_type'', ''event_to_keep'', {{''stim''}}))');
for rate = [fs 500 250]
    [~, R] = evalc('pop_resample(K, rate)');
    local_verify_aligned(tc, R);
end
% several breaks first, without a duration, and a contact removed before the resampling:
% eeg_checkset used to delete one more break each time it ran
tsv = sprintf('onset\tduration\ttrial_type\n2.3001\tn/a\tboundary\n5.1003\tn/a\tboundary\n9.7007\t0\tboundary\n%s', ...
    sprintf('%.1f\t0\tstim\n', 10.5:2:28.5));
f = local_heart_recording(tc, 'leading', fs, n, tsv);
[~, L] = evalc('ieeglab_load(ieeglab_import(f), struct(''event_field'', ''trial_type''))');
tc.verifyEqual(nnz(strcmp({L.event.type}, 'boundary')), 3);
[~, G] = evalc('eeg_checkset(eeg_checkset(pop_select(L, ''nochannel'', {''G2''}), ''eventconsistency''), ''eventconsistency'')');
tc.verifyEqual(nnz(strcmp({G.event.type}, 'boundary')), 3);
for rate = [1000 512 500 256 200]
    [~, R] = evalc('pop_resample(G, rate)');
    A = ieeglab_add_heart(R, false); m = A.pnts - 2;
    tc.verifyEqual(double(A.data(2, 1:m)), double(A.data(1, 1:m)), 'AbsTol', 1e-3, sprintf('%g Hz', rate));
end
% the same in an EDF+ file: annotations of zero duration (EEGLAB's reader drops the first two itself)
if exist('pop_biosig', 'file') == 2 && exist('sopen', 'file') == 2
    d = fullfile(tc.TestData.tmp, 'edfplus'); mkdir(d); f = fullfile(d, 'sub-01_task-rest_ieeg.edf');
    rng(3); x = round(filter(1, [1 -0.95], 20 * randn(1, 30 * 1024)));             % simulated, as in local_heart_recording
    local_edfplus(f, [x; round(50 * randn(1, numel(x))); x], 1024, {'G1', 'G2', 'EKG1'}, [2.3 5.1 9.7 20.2], 'boundary', 25.5);
    local_write(fullfile(d, 'sub-01_task-rest_channels.tsv'), sprintf('name\ttype\nG1\tECOG\nG2\tECOG\nEKG1\tECG\n'));
    [~, L] = evalc('ieeglab_import(f)');
    has = nnz(strcmp({L.event.type}, 'boundary')); tc.verifyGreaterThan(has, 1);
    [~, G] = evalc('eeg_checkset(eeg_checkset(L, ''eventconsistency''), ''eventconsistency'')');
    tc.verifyEqual(nnz(strcmp({G.event.type}, 'boundary')), has);
    for rate = [512 500 200]
        [~, R] = evalc('pop_resample(G, rate)');
        A = ieeglab_add_heart(R, false); m = A.pnts - 2;
        tc.verifyEqual(double(A.data(3, 1:m)), double(A.data(1, 1:m)), 'AbsTol', 1e-3, sprintf('EDF+, %g Hz', rate));
    end
end
% resampled down and back up, the data are as long as the recording again in spite of a cut
W = local_with_pauses(tc, 'downup', fs, 30 * fs, at); hidden = 0;
for len = 9:8:41
    [~, C] = evalc('pop_resample(pop_resample(eeg_eegrej(W, [40001 40000 + len]), 256), fs)');
    hidden = hidden + (C.pnts == W.pnts);
    tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:cut');
end
tc.assertGreaterThan(hidden, 0);
hidden = 0;
for len = 9:8:41                                              % over a pause: its event has no duration
    [~, C] = evalc('pop_resample(pop_resample(eeg_eegrej(W, at(3) + [-5, len - 6]), 256), fs)');
    hidden = hidden + (C.pnts == W.pnts);
    tc.verifyNotEmpty(local_refused(C), sprintf('%d samples cut', len));
end
tc.assertGreaterThan(hidden, 0);
% so a break that the recording does not have is not accepted, whatever the length
E = K; E.event = struct('type', 'boundary', 'latency', 9000.5, 'duration', 100);
tc.verifyError(@() ieeglab_add_heart(E, false), 'ieeglab_add_heart:cut');
E.event.duration = NaN;
tc.verifyError(@() ieeglab_add_heart(E, false), 'ieeglab_add_heart:breaks');
% a break with a duration of its own, as an EDF+ annotation has one, and a cut as long
E = V; E.event = struct('type', {'stim', 'boundary'}, 'latency', {1000, 20001}, 'duration', {0, 3});
E = ieeglab_heart_breaks(E);
[~, R] = evalc('pop_resample(E, 256)');
local_verify_aligned(tc, R);
[~, C] = evalc('pop_resample(eeg_eegrej(E, [40001 40003]), 256)');
tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:breaks');
end

function test_heart_refused_after_a_cut_over_a_pause(tc)
% The boundary event of a cut over a pause of a BrainVision recording takes the
% pause's unknown duration, and the samples that the resampler adds at the other
% pauses can make up for the cut.
fs = 2048; n = 120 * fs + 5;
rng(11); at = 4000 + cumsum(randi([4000 12000], 1, 27));      % first sample after each pause
V = local_with_pauses(tc, 'pauses', fs, n, at);
[~, R] = evalc('pop_resample(V, 256)');
local_verify_aligned(tc, R);
hidden = 0;
for len = [31 61 91]                                          % samples cut, 5 of them before the pause
    [~, C] = evalc('eeg_eegrej(V, at(14) + [-5, len - 6])');
    tc.assertTrue(isnan(C.event(15).duration));
    tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:length');
    [~, C] = evalc('pop_resample(C, 256)');
    hidden = hidden + (C.pnts >= ceil(n / 8));
    tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:length');
    C.event = [];
    tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:length');
end
tc.assertGreaterThan(hidden, 0, 'Some cuts are as long as the samples added at the pauses.');
% resampled in two steps, 8 to 80 samples cut (1 to 10 at 256 Hz), its event or all deleted:
% as many samples as expected for one of them, but the pauses are not in their place
hidden = 0;
for len = 8:8:80
    [~, C] = evalc('eeg_eegrej(V, [60001 60000 + len])');
    C.event([C.event.duration] == len) = [];
    [~, C] = evalc('pop_resample(pop_resample(C, 1000), 256)');
    hidden = hidden + (C.pnts == R.pnts);
    D = C; D.event = [];
    for X = {C, D}, tc.verifyNotEmpty(local_refused(X{1}), sprintf('%d samples cut', len)); end
end
tc.assertGreaterThan(hidden, 0);
% an import that noted no breaks: the pauses cannot be told from such a cut
tc.verifyError(@() ieeglab_add_heart(local_first_import(R), false), 'ieeglab_add_heart:length');
local_verify_aligned(tc, local_first_import(V));
% as many samples as expected, but a break where the recording has none
C = R; C.event(15).latency = C.event(15).latency - 3;
tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:breaks');
end

function id = local_refused(E)
id = '';
try, ieeglab_add_heart(E, false); catch e, id = e.identifier; end
end

function E = local_first_import(E)
% As imported before ieeglab_import noted the breaks of the recording
if isfield(E.ieeglab.heart, 'breaks'), E.ieeglab.heart = rmfield(E.ieeglab.heart, 'breaks'); end
end

function [f, x] = local_heart_recording(tc, name, fs, n, breaks)
% A simulated recording with two contacts and an ECG, the first contact with the
% signal of the ECG. breaks: '' none, a text for events.tsv (.set file), or the
% first samples of the segments of a BrainVision file.
d = fullfile(tc.TestData.tmp, name); mkdir(d);
rng(3);
x = round(filter(1, [1 -0.95], 20 * randn(1, n)));            % slow enough to be resampled to 256 Hz
X = [x; round(50 * randn(1, n)); x];
labels = {'G1', 'G2', 'EKG1'};
local_write(fullfile(d, 'sub-01_electrodes.tsv'), sprintf('name\tx\ty\tz\tsize\nG1\t1\t0\t0\t1\nG2\t2\t0\t0\t1\n'));
local_write(fullfile(d, 'sub-01_task-rest_channels.tsv'), sprintf('name\ttype\nG1\tECOG\nG2\tECOG\nEKG1\tECG\n'));
if isnumeric(breaks)
    base = 'sub-01_task-rest_ieeg'; f = fullfile(d, [base '.vhdr']);
    local_write(f, sprintf(['Brain Vision Data Exchange Header File Version 1.0\r\n[Common Infos]\r\nDataFile=%s.eeg\r\n' ...
        'MarkerFile=%s.vmrk\r\nDataFormat=BINARY\r\nDataOrientation=MULTIPLEXED\r\nNumberOfChannels=3\r\n' ...
        'SamplingInterval=%.10g\r\n[Binary Infos]\r\nBinaryFormat=INT_16\r\n[Channel Infos]\r\n' ...
        'Ch1=G1,,1\r\nCh2=G2,,1\r\nCh3=EKG1,,1\r\n'], base, base, 1e6 / fs));
    mk = sprintf(['Brain Vision Data Exchange Marker File, Version 1.0\r\n[Common Infos]\r\nDataFile=%s.eeg\r\n' ...
        '[Marker Infos]\r\nMk1=New Segment,,1,1,0,20260101000000000000\r\n'], base);
    for k = 1:numel(breaks), mk = [mk sprintf('Mk%d=New Segment,,%d,1,0,20260101000000000000\r\n', k + 1, breaks(k))]; end %#ok<AGROW>
    local_write(fullfile(d, [base '.vmrk']), mk);
    fid = fopen(fullfile(d, [base '.eeg']), 'w', 'l'); fwrite(fid, X, 'int16'); fclose(fid);
    return
end
E = eeg_emptyset(); E.data = single(X); E.nbchan = 3; E.pnts = n; E.trials = 1; E.srate = fs; E.xmin = 0;
E.chanlocs = struct('labels', labels);
E = eeg_checkset(E);
evalc('pop_saveset(E, ''filename'', ''sub-01_task-rest_ieeg.set'', ''filepath'', d)');
f = fullfile(d, 'sub-01_task-rest_ieeg.set');
if ~isempty(breaks), local_write(fullfile(d, 'sub-01_task-rest_events.tsv'), breaks); end
end

function EEG = local_with_pauses(tc, name, fs, n, at)
% The recording above as a BrainVision file with pauses, imported. Without the bva-io
% plugin: a .set file with the same events (breaks without a duration)
if exist('pop_loadbv', 'file') == 2
    f = local_heart_recording(tc, name, fs, n, at);
    [~, EEG] = evalc('ieeglab_import(f)');
    return
end
f = local_heart_recording(tc, name, fs, n, '');
[~, EEG] = evalc('ieeglab_import(f)');
EEG.event = struct('type', 'boundary', 'latency', num2cell([1 at]), 'duration', NaN);
EEG = ieeglab_heart_breaks(eeg_checkset(EEG, 'eventconsistency'));
end

function local_edfplus(f, X, fs, labels, at, name, other)
% EDF+C with records of 1 s and annotations of zero duration: name at the times
% at (s), and a stimulus at other
[C, n] = size(X); rec = n / fs; ann = 60; ns = C + 1;
pad = @(s, w) [char(string(s)) blanks(w - strlength(string(s)))];
all = @(v, w) strjoin(cellfun(@(s) pad(s, w), v, 'UniformOutput', false), '');
same = @(s, w, last) all([repmat({s}, 1, C) {last}], w);
h = [pad(0, 8) pad('X X X X', 80) pad('Startdate 01-JAN-2026 X X X', 80) '01.01.26' '00.00.00' pad(256 * (ns + 1), 8) ...
    pad('EDF+C', 44) pad(rec, 8) pad(1, 8) pad(ns, 4) all([labels {'EDF Annotations'}], 16) same('', 80, '') same('uV', 8, '') ...
    same(-32768, 8, -32768) same(32767, 8, 32767) same(-32768, 8, -32768) same(32767, 8, 32767) same('', 80, '') ...
    same(fs, 8, ann) same('', 32, '')];
fid = fopen(f, 'w', 'l'); fwrite(fid, h, 'char');
for r = 0:rec - 1
    tal = [sprintf('+%d', r) 20 20 0];
    for t = at(floor(at) == r), tal = [tal sprintf('+%.4f', t) 21 '0' 20 name 20 0]; end %#ok<AGROW>
    if floor(other) == r, tal = [tal sprintf('+%.4f', other) 21 '0' 20 'stim' 20 0]; end %#ok<AGROW>
    fwrite(fid, X(:, r * fs + (1:fs))', 'int16');
    fwrite(fid, [tal zeros(1, 2 * ann - numel(tal))], 'uint8');
end
fclose(fid);
end

function local_verify_aligned(tc, EEG)
try
    A = ieeglab_add_heart(EEG, false);
catch e
    tc.verifyFail(['Refused: ' e.message]); return
end
tc.verifyEqual({A.chanlocs.labels}, {'G1', 'G2', 'EKG1'});
m = A.pnts - 2;                                               % its last two samples may be held values
tc.verifyEqual(double(A.data(3, 1:m)), double(A.data(1, 1:m)), 'AbsTol', 1e-3, 'ECG not on the contact with its signal.');
end

function test_mef3_round_trip(tc)
% A small MEF3 session written here, read back by type and by site: values,
% channel order (channels.tsv, not the file's own) and window.
tc.assumeTrue(ieeglab_is_mex('read_mef_ts_data'), 'MEF3 reader not compiled for this platform.');
tc.assumeTrue(ieeglab_is_mex('write_mef_ts_segment_data'), 'MEF3 writer not compiled for this platform.');
tc.assumeNotEmpty(which('writeMef3'), 'MEF3 plugin not installed.');
d = fullfile(tc.TestData.tmp, 'mef'); mkdir(d);
fs = 1000; n = 30 * fs;
names = {'LB1','LA2','EKG','LA1'};                   % file order differs from channels.tsv below
x = round(1000 * sin((1:n) / 37));
data = [x; -x; 2 * x; x + 5];
sess = fullfile(d, 'sub-01_task-ccep_run-01_ieeg.mefd');
evalc('writeMef3(sess, data, fs, names)');
local_write(fullfile(d, 'sub-01_task-ccep_run-01_channels.tsv'), ...
    sprintf('name\ttype\tunits\nLA1\tSEEG\tuV\nLA2\tSEEG\tuV\nLB1\tSEEG\tuV\nEKG\tECG\tuV\n'));
local_write(fullfile(d, 'sub-01_task-ccep_run-01_events.tsv'), ...
    sprintf('onset\tduration\telectrical_stimulation_site\n5\t0\tLA1-LA2\n10\t0\tLA1-LA2\n20\t0\tLB1-LA1\n25\t0\tLB1-LA1\n'));
local_write(fullfile(d, 'sub-01_electrodes.tsv'), ...
    sprintf('name\tx\ty\tz\tsize\nLA1\t1\t0\t0\t1\nLA2\t2\t0\t0\t1\nLB1\t3\t0\t0\t1\n'));
info = ieeglab_import(sess, 'info', true);
tc.verifyEqual(info.labels, {'LA1','LA2','LB1','EKG'});
tc.verifyEqual(info.pnts, n);
tc.verifyEqual(info.sites, {'LA1-LA2','LA1-LB1'}, 'A site is named whatever the polarity.');
[~, E] = evalc('ieeglab_import(sess)');
tc.verifyEqual({E.chanlocs.labels}, {'LA1','LA2','LB1'});
tc.verifyEqual(double(E.data), data([4 2 1], :), 'AbsTol', 1e-3);
[~, E] = evalc('ieeglab_import(sess, ''sites'', {''LB1-LA1''}, ''pad'', [2 2])');
tc.verifyEqual(E.etc.ieeglab_import.first_sample, 18 * fs);
tc.verifyEqual(E.pnts, 9 * fs);
tc.verifyEqual(double(E.data), data([4 2 1], 18 * fs + (1:9 * fs)), 'AbsTol', 1e-3);
tc.verifyEqual(double(E.ieeglab.heart.data), data(3, 18 * fs + (1:9 * fs)), 'AbsTol', 1e-3);   % ECG over the same window
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''electrical_stimulation_site''))');
tc.verifyEqual([L.event.latency], [2 7] * fs + 1);
tc.verifyEqual([L.chanlocs.X], [1 2 3]);
end

function local_write(f, txt)
fid = fopen(f, 'w'); fwrite(fid, txt, 'char'); fclose(fid);
end
